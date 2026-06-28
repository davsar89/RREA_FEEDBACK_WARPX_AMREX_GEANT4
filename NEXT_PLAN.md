# Next Plan: Gourbin v4 Full-Transport Physics Upgrade

## Purpose

Upgrade the current Gourbin/WarpX/AMReX RREA model from the v3/v3-Moller-corrected
transport path to a v4 final-candidate transport path.  The v4 path should use
the reviewed non-Moller package in:

```text
moller_CS/gourbin_non_moller_v4_final_candidate/
```

This package is scientifically useful, but it is not a drop-in replacement for
the current v3 runtime tables.  The current C++ loader and transport code must
be upgraded before any OLIVIA production run uses it.

## High-Level Rule

Do not overwrite or invalidate existing v2/v3/v3-Moller-corrected results.
Treat v4 as a new additive physics path with separate manifests, validators,
Slurm launchers, evidence documents, and final reports.

## Stage 1: Preserve Current Results

- Keep the current v3 and v3-Moller-corrected table sets unchanged.
- Keep current reports and OLIVIA evidence unchanged.
- Add a new table/runtime path, for example:

```text
gourbin_rrea_mc_pic_v4_full_transport_table_set/
```

- Clearly label v4 as the next final-candidate physics path.
- Do not run v4 final production until all validation gates below pass.

## Stage 2: Combine Corrected Hard-Moller With v4 Non-Moller Tables

The v4 package currently says the corrected hard-Moller explicit loss input was
not supplied.  That blocks final use of electron effective drag and ion-pair
yield.

Required work:

- Generate or import a corrected hard-Moller explicit energy-loss table:

```text
electron_hard_moller_energy_loss_air.csv
```

- Use the same hard-secondary threshold as the active Moller production table,
initially:

```text
hard_moller_secondary_threshold_eV = 100000
```

- Regenerate v4 non-Moller tables with the hard-Moller loss input.
- Require the regenerated manifest to record:

```text
hard_moller_loss_supplied = true
```

- Require:
  - `electron_total_effective_drag_air.csv` uses restricted collision loss;
  - `electron_ion_pair_mfp_air.csv` uses the same restricted basis;
  - hard-Moller production and hard-Moller loss subtraction are consistent.

Validation must fail if explicit hard-Moller secondaries are produced but the
corresponding hard-Moller energy loss is not subtracted from continuous drag.

## Stage 3: Add Schema-4 Loader Support

Update `GourbinInteractionTables` so it accepts `schema_version = 4`.

Required loader behavior:

- Accept schema 4 only through an explicit v4 path.
- Preserve existing schema 2 and schema 3 behavior.
- Load the v4 source-anchored scalar tables:
  - `electron_collision_loss_air`
  - `electron_radiative_loss_air`
  - `electron_total_effective_drag_air`
  - `electron_ion_pair_mfp_air`
  - `bremsstrahlung_mfp_air`
  - `brems_photon_energy_cdf_air`
  - `photon_interaction_mfp_air`
  - `photon_channel_probabilities_air`
  - `positron_annihilation_mfp_air`
- Reject old proxy files if present:
  - `compton_recoil_energy_cdf_air.csv`
  - `compton_scatter_angle_cdf_air.csv`
  - `pair_energy_share_cdf_air.csv`
  - `pair_angle_cdf_air.csv`
  - `photoelectric_electron_energy_air.csv`
  - `electron_elastic_transport_mfp_air.csv`
  - `positron_elastic_transport_mfp_air.csv`

The package status `final_candidate_not_drop_in_v3_runtime` is acceptable for
development, but final production requires all runtime contracts to be
implemented and a stricter validator pass.

## Stage 4: Add XCOM Edge-Aware Photon Interpolation

The v4 XCOM photon tables can contain duplicate photon energies at absorption
edges, such as `3203 eV`.  The current loader requires strictly increasing
energy grids and would reject these rows.

Required work:

- Allow duplicate photon energies only in declared XCOM edge-bearing photon
  tables.
- Preserve both sides of an absorption edge.
- Use an explicit interpolation policy:
  - below the edge: use the low-side branch;
  - above the edge: use the high-side branch;
  - at the edge: use a documented side or user-selectable policy.
- Keep strict unique-grid validation for non-edge tables.
- Add tests proving the edge is not averaged away.

## Stage 5: Implement v4 Photon Channel Semantics

The v4 photon channel table separates Rayleigh/full-photon transport from
charged-feedback-producing channels.

Charged-feedback probabilities:

```text
p_compton_charged_feedback
p_photoelectric_charged_feedback
p_pair_nuclear_charged_feedback
p_pair_triplet_charged_feedback
p_sum_charged_feedback
```

Rayleigh/full-photon-transport probability:

```text
p_rayleigh_if_full_photon_transport
```

Required runtime behavior:

- For charged-feedback RREA mode, sample only:
  - Compton,
  - photoelectric,
  - nuclear pair,
  - triplet pair.
- Do not blindly sum all `p_*` columns, because Rayleigh can make the total
  exceed one.
- Treat Rayleigh as:
  - ignored for charged feedback by default, or
  - handled by an optional full-photon-transport mode later.
- Record in diagnostics which policy was used.

## Stage 6: Replace Old Photon Final-State Proxy Samplers

The current C++ photon-feedback path still has old-style separated sampler
calls for some final states.  v4 correctly rejects that pattern.

### Compton

Replace independent recoil-energy and scatter-angle sampling with one coupled
Compton final-state sampler.

Requirements:

- Sample one final state from a Klein-Nishina or bound-electron model.
- Derive scattered photon energy, recoil electron energy, scattering angle,
  and directions from the same draw.
- Conserve energy and momentum within a strict tolerance.
- Record kinematic residual diagnostics.

### Bremsstrahlung

Use v4 Seltzer-Berger/BREMX-derived bremsstrahlung rate and photon-energy CDF.

Requirements:

- Sample photon energy from the v4 CDF.
- Sample angle with the Geant4/Tsai-style runtime contract.
- Rotate the sampled photon direction around the parent electron direction.
- Subtract sampled photon energy from the parent electron.
- Enforce rate-yield consistency in validation.

### Pair Production

Replace independent pair energy-share and angle proxy sampling.

Requirements:

- Split nuclear-field pair and triplet/electron-field pair channels.
- Use a correlated Bethe-Heitler, PENELOPE, Geant4-5D, or validated equivalent
  sampler.
- Always create both electron and positron when above kinetic cutoffs.
- Deposit below-cutoff pair energy consistently into the low-energy mesh/energy
  ledger.
- Reject final promotion if pair final-state sampling is still a proxy.

### Photoelectric

Do not use a constant effective binding-energy proxy as final physics.

Requirements:

- Add EPDL/EADL/G4EMLOW-style shell/subshell probabilities and binding
  energies, or keep photoelectric secondaries fail-closed.
- Select element and shell/subshell.
- Subtract binding energy from the photoelectron.
- Deposit or emit relaxation energy according to the low-energy cutoff policy.
- Reject final promotion if shell data are absent.

## Stage 7: Add Positron Treatment

Use the v4 positron annihilation table.

Required behavior:

- Add in-flight annihilation rate sampling.
- Below positron transport cutoff, sample at-rest annihilation into two
  back-to-back 511 keV photons unless photon transport is explicitly disabled.
- Do not use electron-scaled positron drag as final physics unless a reviewed
  positron stopping/drag source is added.
- Track positron annihilation counters and photon energy budgets.

## Stage 8: Add v4 Validators

Add a strict validator mode, for example:

```powershell
python scripts\validate_gourbin_amrex_final_requirements.py --require-v4-transport
```

It should require:

- schema 4 manifest;
- corrected hard-Moller loss supplied;
- old proxy CDF files absent;
- XCOM edge-aware interpolation enabled;
- brems rate-yield consistency;
- charged-feedback photon channel policy explicit;
- coupled Compton sampler present;
- correlated pair sampler present;
- photoelectric shell/subshell data present, or photoelectric final gate fails;
- positron annihilation handling present;
- no debug fixed source;
- no v3 proxy final-state tables in final templates.

Final v4 promotion must fail until all required runtime contracts are actually
implemented.

## Stage 9: Local And OLIVIA Smoke Tests

### Local/static tests

- `python -m py_compile` for all changed scripts.
- Validate v4 table hashes.
- Validate XCOM edge duplicates are accepted only where allowed.
- Validate pair thresholds:
  - nuclear pair threshold: `1.0219979 MeV`;
  - triplet pair threshold: `2.0439958 MeV`.
- Validate brems CDF endpoints and rate-yield consistency.
- Validate hard-Moller loss subtraction consistency.

### C++/runtime tests

- No-field hard-Moller event-rate test.
- No-field brems yield test.
- Compton one-event kinematic conservation test.
- Pair production one-event conservation test.
- Photoelectric fail-closed test when shell data are absent.
- Positron annihilation smoke.

### OLIVIA tests

Before each meaningful OLIVIA job:

- read OLIVIA docs;
- copy committed source with `git archive HEAD`;
- run `cost`;
- run `dusage`;
- submit through Slurm only.

Run sequence:

1. build-smoke;
2. v4 table/runtime smoke;
3. constant-field calibration;
4. profiled-atmosphere E0 calibration;
5. profiled quench search;
6. final array only after explicit approval.

## Stage 10: Scientific Acceptance Gates

v4 becomes the preferred final-candidate path only after:

- constant-field RREA multiplication is plausible and stable;
- profiled-field calibration reaches the expected multiplication range;
- hard-Moller counters, brems counters, photon counters, pair counters, and
  positron counters are nonzero where expected;
- energy and charge ledgers are bounded and interpretable;
- field quench is evaluated with the corrected local cloud-current closure;
- strict v4 validator passes;
- OLIVIA evidence is recorded in compact docs, without large raw diagnostics.

## Immediate Next Implementation Step

Start with the smallest safe change:

1. copy/import the v4 table package into a tracked v4 table-set directory;
2. add schema-4 manifest parsing in `GourbinInteractionTables`;
3. add explicit failure if a schema-4 manifest is selected before required
   runtime contracts are enabled;
4. add tests proving the current runtime refuses unsafe v4 final promotion.

Only after that should the runtime samplers and v4 OLIVIA smoke jobs be added.
