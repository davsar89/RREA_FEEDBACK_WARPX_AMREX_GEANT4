# Non-Moller v4 Implementation Status

Status: schema-4 table package imported, loader support added, and v4 runtime
uses the calibrated hard-Moller MFP and electron collision-loss scales by
default.

Implemented in this patch:

- Added `gourbin_rrea_mc_pic_v4_full_transport_table_set/` with a
  loader-compatible schema-4 manifest.
- Combined the corrected hard-Moller MFP, secondary CDF, and expected loss with
  the source-anchored v4 non-Moller tables.
- Regenerated restricted electron drag and ion-pair MFP using hard-Moller loss
  subtraction on the ESTAR source grid.
- Preserved v2/v3/v3-Moller-corrected table sets unchanged.
- Added schema-4 parsing to `GourbinInteractionTables` while preserving schema
  1/2/3 behavior.
- Allowed duplicate XCOM edge energies only for schema-4 photon edge-bearing
  tables and charged-feedback channel tables.
- Refused old proxy CDF/table names in schema-4 manifests.
- Added v4 photon charged-feedback channel semantics that exclude Rayleigh and
  split nuclear/triplet pair probabilities.
- Added a coupled free-electron Klein-Nishina Compton final-state sampler for
  schema-4 development runs.
- Added a schema-4 photoelectric shell/subshell CDF, source metadata, runtime
  sampler, binding-energy subtraction, and local relaxation-energy deposit
  accounting.
- Added a schema-4 correlated pair-production runtime sampler for nuclear and
  triplet channels, with threshold checks, energy/momentum-correlated directions,
  nuclear-recoil local deposit, and triplet recoil-electron/positive-ion bookkeeping.
- Changed schema-4 energetic-electron demotion to be energy-cutoff based instead
  of using the v2/v3 instantaneous runaway-threshold classifier as a kill gate;
  this prevents v4 Highland-style scattering from erasing the >=1 MeV profiled
  population before the avalanche can develop.
- Promoted the profiled hard-Moller MFP scale `80.0` into the v4 manifest as
  the current best calibrated default instead of injecting it through debug
  transport-sensitivity flags.
- Promoted the profiled electron collision-loss scale `1.642` into the v4
  manifest as the current best calibrated default. This gives
  `M_peak(E >= 1 MeV) = 2.6637` for the `E0_peak = 90 kV/m` profiled
  calibration window `0..5.33 us`, replacing the diagnostic debug scale used
  during the calibration search.
- Kept the explicit final-production gate:
  - `gourbin.require_v4_final_physics`
- Added v4 table validation and central final-requirements validator gates.
- Added a draft v4 candidate selector and a fail-closed smoke input template.

Still intentionally not final-ready:

- positron-specific collision/drag source data;
- final low-energy e+/e- elastic/multiple-scattering transport model;
- OLIVIA v4 smoke/pilot/final evidence.

The current v4 table validator should pass in source-anchored seed mode:

```bash
python scripts/validate_gourbin_v4_full_transport_tables.py --seed-ok
```

The final-physics validator is expected to fail closed:

```bash
python scripts/validate_gourbin_v4_full_transport_tables.py --require-final-physics
python scripts/validate_gourbin_amrex_final_requirements.py --require-final-physics --require-photon-feedback
```
