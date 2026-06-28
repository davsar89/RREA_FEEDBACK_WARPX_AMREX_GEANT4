# Non-Moller v4 Upgrade Plan

## Executive decision

The handoff in `moller_CS/gourbin_non_moller_v4_handoff/` should not be
renamed into a v3 table set. It changes more than table values: it changes
source provenance, column semantics, channel granularity, and the runtime
physics needed to consume the tables correctly.

Use this naming:

- Keep the current corrected-Moller package as
  `gourbin_rrea_mc_pic_v3_moller_corrected_table_set`.
- Treat `moller_CS/gourbin_non_moller_v4_handoff` as
  `v4_source_anchored_seed`, not final production physics.
- Create the integrated production-candidate package as
  `gourbin_rrea_mc_pic_v4_source_anchored_table_set`.
- Use `schema_version: 4` and
  `transport_model: rrea_mc_pic_v4_source_anchored_photon_feedback` only after
  the runtime can consume the new schemas and samplers.

Assumption for this plan: the corrected electron hard-Moller MFP, hard-Moller
secondary-energy CDF, and hard-Moller explicit energy-loss table are good and
stay unchanged except for manifest integration.

## Why this is v4, not v3

The current schema-3 runtime expects old table contracts:

- scalar tables with `energy_eV` plus a single manifest-selected value column,
- photon channel probabilities named `p_compton`, `p_photoelectric`, `p_pair`,
- independent CDF tables for Compton recoil/angle and pair share/angle,
- proxy elastic and multiple-scattering tables.

The handoff proposes different contracts:

- ESTAR source-row anchored stopping columns such as
  `collision_loss_eV_per_m_stp`,
- XCOM component inverse lengths split into coherent, Compton, photoelectric,
  pair-nuclear, and pair-triplet terms,
- Seltzer-Berger finite-kappa brems MFP and photon-energy CDF generated from
  the same differential source,
- runtime samplers for Compton, pair production, multiple scattering,
  positron annihilation, and brems angles.

Trying to call that "v3" would hide incompatible semantics and make it too
easy to pass proxy tables as final physics. Use v4.

## Current assets

The handoff contains source-anchored seed data for three non-Moller families:

- ESTAR electron collision and radiative stopping anchors.
- XCOM photon component rates and charged-feedback channel probabilities.
- Seltzer-Berger/OpenMC BREMX finite-kappa brems MFP and photon-energy CDF,
  with `mean_photon_energy / brems_mfp == discrete_radiative_loss`.

It deliberately does not solve these final-evidence gaps:

- restricted electron drag after subtracting explicit hard-Moller and explicit
  brems losses,
- positron-specific stopping, scattering, and annihilation,
- correlated Compton final-state sampling,
- photoelectric element/shell/subshell secondaries,
- pair nuclear/triplet split plus correlated final-state sampling,
- electron/positron elastic and multiple-scattering transport.

## Upgrade principles

1. Preserve reproducibility: every generated table must pin source file SHA256,
   generator SHA256, generation config, and output SHA256.
2. Preserve the current final evidence: do not mutate old v2/v3 evidence
   folders. Add v4 beside them.
3. Make proxy status machine-readable: a validator must reject final promotion
   if any required process is `proxy`, `seed`, or `not_generated`.
4. Keep Moller fixed and scoped: v4 imports corrected Moller tables but does
   not revisit their physics.
5. Prefer runtime differential samplers when final-state variables are
   correlated. Tables are best for scalar rates, anchors, source probabilities,
   and brems photon-energy inverse CDFs.

## Phase 0: Quarantine and status cleanup

Goal: prevent accidental final claims while v4 is being built.

Actions:

- Add or update a status document saying:
  - `v3_moller_corrected` has corrected Moller but inherited proxy non-Moller
    physics.
  - `gourbin_non_moller_v4_handoff` is source-anchored seed data only.
  - final photon-feedback evidence must use a v4 manifest after validation.
- Do not point `cases/gourbin_2024/final_selected_physics_manifest.json` at v4
  yet.
- Add a validator rule that rejects v4 final promotion unless
  `physics_validation_status == "passed_final_candidate"` and all required
  process statuses are final-ready.

Acceptance:

- Existing v3 evidence remains reproducible.
- No final selector points to seed-only non-Moller data.

## Phase 1: Import the handoff as source seed

Goal: copy the source-anchored seed into a permanent repo location without
claiming it is final.

Suggested paths:

```text
data/gourbin_2024/non_moller_v4_source_seed/
  source_data/
  README.md
  docs/STRICT_STATUS.md

scripts/build_gourbin_v4_source_anchored_tables.py
scripts/validate_gourbin_v4_source_anchored_tables.py
```

Initial table output path:

```text
gourbin_rrea_mc_pic_v4_source_anchored_table_set/
  mc_tables/
  source_data/
  manifest.rrea_mc_pic_v4_source_anchored.json
  inventory.sha256.json
  README.md
```

Actions:

- Copy source data from the handoff:
  - `nist_estar_air.csv`
  - `nist_xcom_air.csv`
  - `seltzer_berger_bremx_air_mixture.csv`
  - `seltzer_berger_bremx_air_components.csv`
  - related metadata JSON files.
- Preserve the handoff generator initially, then refactor it into the repo
  naming conventions.
- Regenerate the seed tables locally and confirm the output hashes match the
  handoff manifest or intentionally record why they differ.
- Normalize README/status text to ASCII to avoid the current mojibake in
  "Moller".

Acceptance:

- The generator runs offline with only Python standard library.
- Regenerated ESTAR, XCOM, and brems seed tables are byte-stable.
- `SHA256SUMS` passes for copied source files.

## Phase 2: Define schema 4

Goal: make the new physics contracts explicit before runtime work starts.

Manifest additions:

```json
{
  "schema_version": 4,
  "table_class": "rrea_per_particle_mc_pic_source_anchored_photon_feedback",
  "transport_model": "rrea_mc_pic_v4_source_anchored_photon_feedback",
  "table_variant": "moller_corrected_non_moller_source_anchored",
  "physics_validation_status": "seed|proxy|passed_final_candidate",
  "hard_moller_model": "integrated_free_electron_moller_delta_ray",
  "hard_moller_secondary_threshold_eV": 100000.0,
  "brems_photon_cutoff_fraction": 0.05,
  "reference_density_g_cm3": 0.00120479,
  "density_scaling": {
    "stopping_eV_per_m": "multiply by rho/rho0",
    "inverse_m": "multiply by rho/rho0",
    "mfp_m": "divide by rho/rho0"
  },
  "process_status": {
    "moller": "validated",
    "electron_stopping": "source_anchored_seed",
    "brems_energy": "source_anchored_seed",
    "photon_rates": "source_anchored_seed",
    "compton_final_state": "not_final_until_runtime_sampler",
    "pair_final_state": "not_final_until_runtime_sampler",
    "photoelectric_final_state": "not_final_until_shell_model",
    "positron_transport": "not_final_until_positron_specific_model",
    "multiple_scattering": "not_final_until_transport_model"
  }
}
```

Table entry additions:

- `source_kind`: for example `nist_estar_direct`, `nist_xcom_direct`,
  `seltzer_berger_bremx`, `integrated_moller`, `runtime_model`.
- `source_status`: one of `validated_source_anchored`,
  `engineering_proxy_not_for_final_evidence`, `runtime_model_required`.
- `value_column_stp`: for density-scaled values stored at reference density.
- `runtime_role`: for example `continuous_loss_anchor`, `event_mfp`,
  `conditional_inverse_cdf`, `component_rates`.
- `required_for_final`: boolean.

Acceptance:

- The schema can represent seed, proxy, and final-ready statuses separately.
- A final validator can reject incomplete process coverage without parsing
  prose.

## Phase 3: Generate source-anchored scalar tables

Goal: replace smooth proxy rate/stopping tables with direct-source tables.

### Electron ESTAR anchors

Generate:

```text
electron_collision_loss_air.csv
electron_radiative_loss_air.csv
electron_total_stopping_anchor_air.csv
```

Use handoff formulas:

```text
1 MeV cm^2/g -> 1e6 eV/MeV * 100 cm/m * rho0_g_cm3
              -> 120479 eV/m at rho0 = 0.00120479 g/cm^3
```

Runtime policy:

- Use collision stopping as an unrestricted source anchor.
- Compute restricted continuous collision loss by subtracting explicit
  hard-Moller loss above the hard-secondary threshold.
- Do not use `electron_total_stopping_anchor_air.csv` directly as runtime drag;
  it is an audit/anchor table.

### XCOM photon component rates

Generate:

```text
photon_interaction_mfp_air.csv
photon_channel_probabilities_air.csv
```

Store component inverse lengths:

- coherent/Rayleigh inverse length,
- Compton inverse length,
- photoelectric inverse length,
- pair-nuclear inverse length,
- pair-triplet/electron-field inverse length,
- charged-feedback total inverse length,
- optional full-photon total including coherent scattering.

Runtime policy:

- Charged feedback may exclude coherent scattering if the manifest states this
  explicitly.
- Derive channel probabilities from inverse lengths at runtime when possible.
  Storing probabilities is okay as a validator cross-check, not the source of
  truth.

### Seltzer-Berger brems

Generate:

```text
bremsstrahlung_mfp_air.csv
brems_photon_energy_cdf_air.csv
```

Use one source and one cutoff for both rate and energy CDF. Validate:

```text
mean_photon_energy_eV / brems_mfp_m_stp
  == discrete_radiative_loss_eV_per_m_stp
```

Important cutoff decision:

- The handoff uses `kappa_min = 0.05` because that is the finite grid available.
- If the physical photon cutoff is not 5 percent of electron energy, v4 must
  either fetch/generate lower-kappa differential data or model soft radiative
  loss separately.
- Do not silently use a 5 percent cutoff if the runtime `gourbin.photon_cutoff`
  is an absolute eV threshold.

Acceptance:

- ESTAR source anchors match source rows to roundoff.
- XCOM unit conversion anchors pass.
- Brems rate-yield consistency error remains near machine precision.
- Tables have complete process status metadata.

## Phase 4: Integrate corrected Moller into v4

Goal: combine validated Moller and non-Moller seed tables without regenerating
Moller physics.

Actions:

- Copy from `gourbin_rrea_mc_pic_v3_moller_corrected_table_set`:
  - `electron_hard_moller_mfp_air.csv`
  - `electron_moller_secondary_cdf_air.csv`
  - `electron_hard_moller_energy_loss_air.csv`
  - Moller source metadata.
- Preserve Moller manifest metadata:
  - `hard_moller_model`
  - `hard_moller_secondary_threshold_eV`
  - `electron_density_STP_m3`
  - references and source hashes.
- Add a cross-process validator:
  - `electron_collision_loss_unrestricted >= electron_hard_moller_energy_loss`
    for energies where both apply, or fail with a clear explanation.
  - restricted collision loss is nonnegative after subtracting explicit Moller
    loss.

Acceptance:

- Moller hashes match the accepted corrected table set.
- Restricted collision loss is nonnegative.
- v4 manifest clearly says Moller is validated and unchanged.

## Phase 5: Update schema-4 runtime loading

Goal: make `GourbinInteractionTables` consume v4 tables intentionally.

Required code changes:

- Add `IsRreaMcPicV4SourceAnchored()`.
- Load schema-4 scalar tables by new column names:
  - `collision_loss_eV_per_m_stp`,
  - `radiative_loss_total_eV_per_m_stp`,
  - `brems_mfp_m_stp`,
  - `charged_feedback_mfp_m_stp`,
  - component inverse-length columns for photon channels.
- Preserve schema-3 loading for old evidence.
- Reject schema 4 if process status is seed/proxy while running with
  `--require-final-physics`.
- Make density scaling explicit for `_stp` columns.
- Support extra table columns without requiring old value-column names.

Runtime behavior changes:

- Electron continuous drag in photon-feedback mode becomes:

```text
restricted_collision_loss
  = max(0, ESTAR_collision_loss - explicit_hard_moller_energy_loss)
```

- Brems event rate uses `brems_mfp_m_stp / density_ratio`.
- Brems sampled photon energy uses the Seltzer-Berger inverse CDF.
- Electron energy is reduced by continuous restricted collision loss and by
  sampled hard-Moller and brems events.

Acceptance:

- A schema-4 table smoke binary loads the manifest and queries all scalar
  tables at anchor energies.
- Schema-2 and schema-3 smoke tests still pass.
- Schema-4 seed manifests cannot be used for final mode until all required
  process statuses are final-ready.

## Phase 6: Replace brems angle proxy

Goal: avoid keeping the old independent angle CDF as final physics.

Recommended approach:

- Keep pretabulated Seltzer-Berger photon energy CDF.
- Sample brems photon angle at runtime conditional on primary energy and
  sampled photon fraction.
- Start with a documented high-energy small-angle model if full angular data is
  not available.
- Always sample random azimuth; do not deflect only in the RZ plane.

Acceptance:

- Brems energy and angle are not independent proxy CDFs in final manifests.
- Energy, direction normalization, and azimuth uniformity tests pass.

## Phase 7: Replace Compton proxy CDFs with a correlated sampler

Goal: remove independent recoil-energy and scatter-angle tables.

Minimum acceptable implementation:

- Free-electron Klein-Nishina runtime sampler.
- One sampled scatter angle determines:

```text
E_gamma_prime = E_gamma / (1 + alpha * (1 - cos_theta))
T_recoil      = E_gamma - E_gamma_prime
```

- Sample azimuth uniformly.
- Compute photon and recoil-electron directions consistently.

Later upgrade:

- Add bound-electron/Livermore or Penelope shell corrections if low-energy
  photon feedback is important.

Acceptance:

- Independent `compton_recoil_energy_cdf_air.csv` and
  `compton_scatter_angle_cdf_air.csv` are absent from final v4 manifests.
- A deterministic Monte Carlo test validates energy conservation and Compton
  kinematics for sampled events.

## Phase 8: Replace photoelectric proxy with shell/subshell model

Goal: remove the single `E_gamma - 520 eV` effective binding proxy.

Minimum final-candidate path:

- Add source data for dry-air element shell/subshell binding energies and
  photoelectric subshell probabilities, preferably EPDL/EADL or Geant4
  Livermore-equivalent data.
- Select element and shell/subshell from relative component probabilities.
- Compute:

```text
photoelectron_energy = E_gamma - binding_energy
```

- Deposit relaxation energy locally unless explicit fluorescence/Auger
  transport is added.

Acceptance:

- Shell probabilities sum to one for each photon energy.
- Photoelectron energy is nonnegative and below photon energy.
- Air K-edge behavior is source-anchored, not a constant-binding proxy.

## Phase 9: Replace pair-production proxy with split channels and correlated final state

Goal: replace independent energy-share and angle CDFs.

Actions:

- Keep XCOM pair-nuclear and pair-triplet inverse lengths separate.
- Channel thresholds:
  - nuclear-field pair: `E >= 2*m_e*c^2 = 1.0219979 MeV`,
  - triplet/electron-field pair: `E >= 4*m_e*c^2 = 2.0439958 MeV`.
- Implement correlated final-state sampling:
  - first acceptable: documented Bethe-Heitler/Tsai-style runtime sampler,
  - preferred: Penelope/Geant4-style model with correlated energies and angles.
- For triplet production, account for recoil electron energy.

Acceptance:

- Pair probabilities are zero below their respective thresholds after
  interpolation.
- Energy conservation holds per sampled event.
- Electron and positron directions are normalized and sampled with random
  azimuth/correlation.

## Phase 10: Upgrade positron transport

Goal: stop using electron-like scaled proxy tables for positrons.

Required processes:

- Positron collision stopping / Bhabha ionization.
- Positron bremsstrahlung, either source-anchored or a documented model.
- In-flight annihilation MFP and final-state sampler.
- At-rest or below-cutoff annihilation/deposition policy.
- Positron multiple scattering using the same recognized transport framework
  as electrons.

Implementation approach:

- If a full positron source table is not yet available, mark positron transport
  as `proxy_not_for_final_evidence`.
- Do not promote photon-feedback pair-production evidence while positron
  annihilation and positron-specific stopping are absent.

Acceptance:

- Positron process status is final-ready or final validation refuses pair/positron
  claims.
- Diagnostics include positron annihilation counts/weights if enabled.

## Phase 11: Upgrade elastic and multiple scattering

Goal: replace energy-only proxy scattering tables with a recognized transport
model.

Preferred final path:

- Goudsmit-Saunderson / Wentzel / Penelope / Geant4-equivalent electron and
  positron multiple scattering.

Practical intermediate path:

- Use a step-dependent Highland-Lynch-Dahl sanity model for MeV+ transport,
  with dry-air radiation length as source data.
- Compute RMS angle at runtime from energy, density, and actual step length.
- Sample full 3D angular deflection with random azimuth.

Do not store a final universal `theta_rms_per_sqrt_m` table unless the model
is explicitly defined and validated against source anchors.

Acceptance:

- Scattering depends on step length and density at runtime.
- Azimuth distribution is uniform.
- Projected RMS agrees with the chosen model in deterministic statistical tests.

## Phase 12: Validators

Create `scripts/validate_gourbin_v4_source_anchored_tables.py` with these
hard gates.

Source/provenance:

- All source files exist and match manifest SHA256.
- Generator file SHA256 and generation config SHA256 are recorded.
- Source row counts and energy ranges match metadata.
- No table with `engineering_proxy_not_for_final_evidence` can pass final mode.

ESTAR:

- Conversion factor `120479 eV/m per MeV cm^2/g` is tested.
- Collision/radiative anchors match source rows within roundoff.
- Density-effect caveat is recorded for high-energy density-varying runs.

XCOM:

- Conversion factor `0.120479 inverse_m per cm^2/g` is tested.
- Component inverse lengths are nonnegative.
- Channel probabilities sum to one for charged-feedback channels.
- Nuclear-pair and triplet-pair probabilities are zero below their thresholds.
- Absorption-edge duplicate rows are handled intentionally.

Brems:

- CDF groups include exact `cdf_u=0` and `cdf_u=1`.
- CDF primary range covers brems MFP primary range.
- `mean_photon_energy / brems_mfp == discrete_radiative_loss`.
- Runtime photon cutoff is compatible with the finite-kappa cutoff used by the
  table.

Moller cross-check:

- Corrected Moller hashes match accepted source.
- Restricted collision loss after Moller subtraction is nonnegative.

Runtime samplers:

- Compton: energy-angle relation and energy conservation.
- Pair: threshold, channel split, and event energy conservation.
- Photoelectric: shell probabilities and energy bounds.
- Multiple scattering: RMS and azimuth.
- Positron annihilation: channel count and energy conservation.

Acceptance:

- `--seed-ok` can pass the current handoff-derived subset.
- `--require-final-physics` fails until all runtime samplers/processes are
  implemented and validated.

## Phase 13: Runtime smoke and statistical tests

Add deterministic tests that can run locally without expensive WarpX cases:

- `gourbin_interaction_tables_v4_smoke`: loads schema 4, samples each process
  at anchor energies, verifies bounds.
- `test_gourbin_v4_brems_rate_yield.py`: samples many brems photons and checks
  mean energy times rate against the table.
- `test_gourbin_v4_compton_kinematics.py`: samples Compton events and checks
  energy-angle consistency.
- `test_gourbin_v4_pair_kinematics.py`: checks thresholds and energy sums.
- `test_gourbin_v4_density_scaling.py`: checks MFP/loss scaling by density.
- `test_gourbin_v4_scattering_statistics.py`: checks RMS and azimuth.

Acceptance:

- These tests run before any OLIVIA job.
- Tests are deterministic under fixed RNG seed.
- They are separate from full RREA production simulations.

## Phase 14: Templates and launchers

Add new v4 paths instead of overwriting v3:

```text
cases/gourbin_2024/amrex_final_templates_v4_source_anchored/
cluster/olivia/slurm_gourbin_v4_transport_smoke.sbatch
cluster/olivia/slurm_gourbin_v4_two_rate_pilot.sbatch
cluster/olivia/slurm_gourbin_v4_self_field_final_array.sbatch
```

Template changes:

- `gourbin.transport_model = rrea_mc_pic_v4_source_anchored_photon_feedback`
- `gourbin.interaction_table_manifest =
  gourbin_rrea_mc_pic_v4_source_anchored_table_set/manifest.rrea_mc_pic_v4_source_anchored.json`
- preserve strict guards:
  - max optical depth per substep,
  - max subcycles,
  - table energy guard fraction,
  - final-physics-required switch.

Do not update `final_selected_physics_manifest.json` until v4 local and OLIVIA
smoke/pilot evidence exists. Use a separate draft selector first:

```text
cases/gourbin_2024/v4_candidate_selected_physics_manifest.json
```

## Phase 15: OLIVIA execution gate

Follow the local OLIVIA docs before any Slurm job. For this plan:

1. Run local static validators and smoke tests.
2. Use `git archive HEAD` or a controlled source bundle.
3. On OLIVIA, check:
   - `cost`
   - `dusage` or the documented environment-clean retry.
4. Build the native executable with schema-4 support.
5. Submit only Slurm jobs, no expensive login-node simulations.
6. Run in order:
   - v4 table/runtime smoke,
   - one short transport smoke,
   - two-rate pilot,
   - nine-case final array only after explicit approval.

Acceptance:

- Slurm logs and reduced diagnostics record table manifest SHA, source commit,
  executable SHA, transport model, and process validation status.
- Final validation refuses any run with seed/proxy process status.

## Phase 16: Promotion criteria

Promote v4 only when all are true:

- Corrected Moller tables are included unchanged and hash-pinned.
- ESTAR/XCOM/Seltzer-Berger source data are hash-pinned and validated.
- Brems MFP/CDF passes rate-yield consistency.
- Runtime Compton sampler replaces independent Compton CDFs.
- Pair production has split nuclear/triplet rates and correlated final-state
  sampling.
- Photoelectric secondaries are shell/subshell based or explicitly disabled
  from final charged-feedback claims.
- Positron stopping/scattering/annihilation are either final-ready or pair and
  positron feedback claims are not allowed.
- Multiple scattering uses a documented runtime transport model.
- Local deterministic tests pass.
- OLIVIA smoke and two-rate pilot pass.
- Final selected physics manifest points to the v4 manifest SHA and records
  `selected_for_final: true` only after evidence exists.

## Suggested implementation order

1. Import seed sources and create v4 generator/manifest skeleton.
2. Add v4 table validator with `--seed-ok` and `--require-final-physics`.
3. Add schema-4 loader support for ESTAR, XCOM, brems, and existing corrected
   Moller.
4. Add brems rate-yield runtime smoke.
5. Add Compton runtime sampler and tests.
6. Add XCOM channel split in runtime.
7. Add pair sampler and tests.
8. Add photoelectric shell model or final-claim blocker.
9. Add positron-specific transport/annihilation or final-claim blocker.
10. Add scattering model and tests.
11. Add v4 templates and OLIVIA smoke launcher.
12. Run local validation, OLIVIA smoke, pilot, then final array only with
    explicit approval.

## Main risks to watch

- The handoff brems table uses `kappa_min=0.05`. This may not match the runtime
  absolute photon cutoff. Resolve this before final use.
- Direct ESTAR density scaling is only a fixed mass-stopping approximation;
  high-energy density-effect-sensitive runs may need recomputed density effect.
- XCOM edge interpolation must handle duplicate edge rows and thresholds
  intentionally.
- Better tables alone are not enough: current schema-3 runtime consumes
  independent Compton/pair CDFs and RZ-plane scattering proxies.
- Current `cases/gourbin_2024/final_selected_physics_manifest.json` still
  points at the older v3 photon-feedback manifest. Update selection only after
  the v4 path is validated.

## Immediate next task

The next concrete implementation task should be:

1. Copy the handoff source data into a permanent v4 seed directory.
2. Create `scripts/build_gourbin_v4_source_anchored_tables.py`.
3. Create `scripts/validate_gourbin_v4_source_anchored_tables.py`.
4. Generate `gourbin_rrea_mc_pic_v4_source_anchored_table_set/` with:
   - corrected Moller tables from the accepted v3 corrected set,
   - ESTAR source anchors,
   - XCOM component rates,
   - Seltzer-Berger brems MFP/CDF,
   - manifest process statuses that keep the set seed-only until runtime
     samplers are done.
