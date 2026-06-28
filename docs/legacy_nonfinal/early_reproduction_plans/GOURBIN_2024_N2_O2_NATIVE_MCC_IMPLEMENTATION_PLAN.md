# Gourbin 2024 N2/O2 Native-MCC Implementation Plan

## Summary

Build the next WarpX/RREA runner version as a minimal N2/O2 native
`background_mcc` air model.  The goal is to replace the artificial
`collision_fraction -> low_energy_source -> positive_ion_density` source chain
with native electron collisions against separate N2 and O2 neutral backgrounds,
native N2+ and O2+ macro-ion production, low-energy electron density read from
native electron particles below 1 keV, local negative-ion attachment as a fluid
surrogate, and the existing conductivity-based field feedback.

Photon and positron physics are intentionally unchanged in this pass.

## Physical Defaults

- Neutral air density: `6.25e24 m^-3` (`0.25 * 2.5e25 m^-3`).
- N2 fraction: `0.78084`, giving `4.88025e24 m^-3`.
- O2 fraction: `0.20946`, giving `1.309125e24 m^-3`.
- Remaining dry-air fraction is ignored for this minimal pass.
- Air temperature: `216.65 K`.
- N2 ionization energy: `15.58 eV`.
- O2 ionization energy: `12.07 eV`.
- Seed schedule, 10,000 seed macro-electron cap, paper grid, 0.25 STP setup,
  12 km metadata, and `-400 kV/m` initial acceleration field stay unchanged.

## Implementation Steps

1. Add a guarded N2/O2 cross-section package under
   `data/gourbin_2024/mcc_n2_o2_cross_sections/`.
2. Add a tiny PyWarpX N2/O2 MCC smoke that configures two `background_mcc`
   collision blocks on the same electron species and writes openPMD diagnostics
   for `electrons`, `n2_ions`, and `o2_ions`.
3. Add `--air-model surrogate|n2_o2_mcc` to
   `scripts/gourbin_unified_native_feedback_attempt.py`, keeping `surrogate` as
   the default.
4. Under `n2_o2_mcc`, configure native N2+/O2+ species and two MCC collision
   blocks, while preserving seed injection and native field writes.
5. Replace the fake low-energy/ion source under MCC mode with native particle
   histograms:
   - electrons below 1 keV become `low_energy_electron_density_m3`;
   - `n2_ions` and `o2_ions` become component and total positive-ion density.
6. Keep local negative-ion attachment as a fluid surrogate and drive
   conductivity from MCC-derived low-energy electron density.
7. Extend JSON/CSV/NPZ outputs with air-model metadata, N2/O2 ion weights,
   native low/high electron weights, and component density arrays.

## Cross-Section Guard

The current workspace only has crude effective dry-air MCC tables.  If real
N2/O2 molecular cross-section tables are not present, the implementation may
generate placeholder split tables from the current effective-air tables.

Placeholder tables must be marked:

- `provenance_kind: split_effective_air_placeholder`
- `science_promotion_allowed: false`

Runs using those tables are valid plumbing and sensitivity tests only.  They
must not be promoted as final science-grade reproduction evidence.

## Serial Test Ladder

Use `C:\Users\david\miniconda3\envs\warpx-rrea\python.exe`.

1. Compile:
   `python -m py_compile scripts\gourbin_pywarpx_n2_o2_mcc_smoke.py scripts\gourbin_unified_native_feedback_attempt.py`
2. Tiny MCC smoke:
   `python scripts\gourbin_pywarpx_n2_o2_mcc_smoke.py --max-steps 10`
3. Tiny unified smoke with `--air-model n2_o2_mcc`, 8 x 16 cells, 2 steps.
4. Partial high-rate pilot with `rate_2.94e21`, 240 x 600 cells, 20 steps.
5. Full high-rate pilot only if the previous checks pass.
6. Low-rate pilot `rate_2.94e13` only after high-rate behavior is coherent.

Do not run all nine rates in this pass.

## Stop/Go Criteria

Stop before full high-rate if two-background MCC cannot initialize, ion species
cannot be read from openPMD, particle arrays contain non-finite values, macro
counts or memory grow unexpectedly, native field writes regress, or the MCC mode
still sources low-energy density from the fake collision fraction.

Proceed from high-rate to low-rate only if seed macro-particles are consumed,
native electrons and ions are readable, peak RSS is acceptable, density
diagnostics clearly come from native MCC readback, and the field-feedback path
remains bound.

## Validation Questions

The upgraded pilot must answer whether N2/O2 MCC produces enough low-energy
electron density to matter, whether positive-ion production scales with
macro-particle weight, whether the high-rate case screens the field, whether
that screening is caused by MCC-derived density rather than a hand-tuned source,
whether low-rate remains weak relative to high-rate, whether macro counts remain
stable under the seed cap, and whether memory remains near the previous
RAM-light scale.
