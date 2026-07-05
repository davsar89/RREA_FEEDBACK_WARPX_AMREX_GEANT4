# Non-Moller v4 Implementation Status

Status: schema-4 table package imported, loader support added; the v4 runtime
uses PHYSICAL unit scales (all calibration scales retired to 1.0 by the
2026-07 transport fixes, `PHYSICS_FIX_2026_07.md`) and the 2026-07 scattering
review (`SCATTERING_REVIEW_2026_07.md`) replaced the leading-term Bhabha model
with the full DCS (T_max = K), fixed the brems rate discretization and Tsai
angle sampler, added soft radiative drag and GEANT4-anchored positron brems
suppression, corrected the annihilation final-state sampler to exact Heitler,
fixed the Highland log argument, and added two loader tables (29 total).
Historical items below describe the original v4 import; the scale-promotion
bullets are retained as history only -- those scales are now rejected by the
loader.

Implemented in this patch:

- Added `rrea_transport_tables/` with a
  loader-compatible schema-4 manifest.
- Combined the corrected hard-Moller MFP, secondary CDF, and expected loss with
  the source-anchored v4 non-Moller tables.
- Regenerated restricted electron drag and ion-pair MFP using hard-Moller loss
  subtraction on the ESTAR source grid.
- Preserved v2/v3/v3-Moller-corrected table sets unchanged.
- Added schema-4 parsing to `RreaInteractionTables` while preserving schema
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
- Fixed schema-4 below-cutoff photon/local-energy accounting so Compton residual
  photons, photoelectric relaxation energy, pair nuclear recoil, positron brems
  photons, and annihilation photons create ion-pair-weighted local deposits with
  consistent `W_air` energy-ledger bookkeeping.
- Fixed schema-4 below-cutoff pair positrons so they thermalize residual kinetic
  energy, annihilate at rest through the runtime two-gamma policy, and keep the
  target positive-ion bookkeeping instead of silently disappearing.
- Changed schema-4 energetic-electron demotion to be energy-cutoff based instead
  of using the v2/v3 instantaneous runaway-threshold classifier as a kill gate;
  this prevents v4 Highland-style scattering from erasing the >=1 MeV profiled
  population before the avalanche can develop.
- Promoted the profiled hard-Moller MFP scale `80.0` into the v4 manifest as
  the current best calibrated default instead of injecting it through debug
  transport-sensitivity flags. The same hard-delta MFP scale is also applied
  to hard-Bhabha positron secondary-electron production so the calibrated
  electron and positron inelastic channels stay comparable.
- Promoted the profiled electron collision-loss scale `0.15` and
  electron scattering-theta scale `0.5` into the v4 manifest as the current
  best calibrated defaults. Together with hard-Moller MFP scale `80.0`, these
  give `M(E >= 1 MeV) = 14.58` at the end of the above-threshold field region
  for the `E0_peak = 100 kV/m` profiled calibration, compared with the analytic
  target `14.63`.
- Added positron-specific runtime transport hooks for v4 collision/drag,
  hard-Bhabha electron-secondary creation, bremsstrahlung, annihilation, and
  multiple-scattering tables, including opposite-charge electric-field work.
- Removed the old explicit v4 runtime unlock flag; schema-4 full transport now
  loads as the current best available runtime model by default.
- Added v4 table validation and central final-requirements validator gates.
- Added a v4 current-transport selector and smoke input template.

Scientific claims still require matching v4 run evidence and validation, but
normal v4 runs no longer need a special runtime unlock flag.

The current v4 table validator should pass when all table artifacts are present:

```bash
python scripts/validate_rrea_full_transport_tables.py
```

Strict evidence validation remains available for run/result promotion:

```bash
python scripts/validate_rrea_amrex_final_requirements.py --require-final-physics --require-photon-feedback
```
