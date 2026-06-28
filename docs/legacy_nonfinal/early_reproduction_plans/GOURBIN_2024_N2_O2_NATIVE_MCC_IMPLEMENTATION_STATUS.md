# Gourbin 2024 N2/O2 Native-MCC Implementation Status

## Implemented

- Added guarded N2/O2 MCC constants and cross-section setup in
  `scripts/gourbin_n2_o2_mcc_common.py`.
- Generated `data/gourbin_2024/mcc_n2_o2_cross_sections/` with N2/O2 elastic
  and ionization tables.
- Marked the generated tables as `split_effective_air_placeholder` with
  `science_promotion_allowed: false`.
- Added `scripts/gourbin_pywarpx_n2_o2_mcc_smoke.py`.
- Added `--air-model surrogate|n2_o2_mcc` to the unified native feedback
  runner, with `surrogate` still the default.
- Added native `n2_ions` and `o2_ions` species, two WarpX `background_mcc`
  collision blocks, native ion/electron readback, MCC-derived ion densities,
  MCC-derived sub-keV electron density, and output metadata.
- Kept photon physics unchanged.

## Serial Tests Run

- Compile passed for the new smoke, shared helper, openPMD helper, and unified
  runner.
- Tiny standalone N2/O2 MCC smoke passed.
  - openPMD saw `electrons`, `n2_ions`, and `o2_ions`.
  - Peak RSS: about `72 MB`.
- Tiny unified 2-step MCC smoke passed.
  - All five final solver surfaces ready.
  - Peak RSS: about `76 MB`.
- Paper-grid 20-step high-rate partial passed after changing the validation
  invariant to MCC electron-ionization balance.
  - Native positive-ion weight: `1.178352e13`.
  - Peak RSS: about `116 MB`.
- Paper-grid full high-rate pilot passed.
  - Case: `rate_2.94e21`.
  - Seed macro-electrons consumed: `10000 / 10000`.
  - Active electron macro-particles at end: `421728`.
  - Native N2+ macro-particles at end: `323893`.
  - Native O2+ macro-particles at end: `87835`.
  - Native total positive-ion weight: `2.0215021344e17`.
  - Native MCC electron-ionization balance relative error: `0.0`.
  - Peak RSS: `319881216 bytes`.

## Stop/Go Outcome

The full high-rate pilot did not meet the go condition for a low-rate run.

- MCC produced a large positive-ion population.
- MCC did not produce any native sub-keV electron density under the current
  energy classification: `native_low_energy_electron_weight_lt_1keV = 0.0`.
- Conductivity stayed zero because the feedback model is driven by sub-keV
  electron density.
- Acceleration-field fraction stayed unchanged:
  - mean: `1.0`
  - minimum: `1.0`
  - fraction below 50 percent: `0.0`

The ladder therefore stopped after the high-rate case as planned.  A low-rate
pilot and nine-rate scan are deferred until the model produces physically
coherent low-energy electron density or a revised feedback mechanism is chosen.

## Main Interpretation

This implementation proves that the local WarpX/PyWarpX build can run separate
N2/O2 native MCC backgrounds with native N2+/O2+ ion production on the paper
grid.  In the current minimal model, however, the conductivity-coupled field
screening still does not activate because the native MCC product electrons are
not classified into the sub-keV density channel.  The result is useful, but not
science-promotable because the molecular cross sections are placeholder tables
derived from the previous effective-air tables.
