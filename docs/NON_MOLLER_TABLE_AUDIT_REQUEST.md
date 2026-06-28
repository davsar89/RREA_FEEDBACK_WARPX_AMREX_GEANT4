# Non-Moller RREA Table Audit Request

We are working on the WarpX/Gourbin RREA MC/PIC photon-feedback table set.

Important scope constraint:

- Assume the corrected electron hard-Moller mean-free-path, secondary-energy CDF, and hard-Moller energy-loss tables are good.
- Do not spend review effort re-litigating Moller physics unless you find a direct consistency problem with a non-Moller process.
- The goal is to identify the best possible source data, formulas, validation checks, and table schemas for upgrading the remaining electron, photon, and positron interaction tables later.

Current table context:

- Current selected table set: `gourbin_rrea_mc_pic_v3_moller_corrected_table_set/`
- The selected set inherits most non-Moller tables from `gourbin_rrea_mc_pic_v3_photon_feedback_table_set/`.
- Main inherited-table generator: `gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_v3_photon_feedback_tables.py`
- Current validator: `gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py`
- Native runtime consumers:
  - `native_amrex_gourbin/src/GourbinInteractionTables.cpp`
  - `native_amrex_gourbin/include/gourbin/GourbinInteractionTables.H`
  - `native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp`

Please audit the non-Moller tables/processes and recommend science-grade upgrades.

High-priority tables/processes:

1. Electron and positron stopping/drag
   - `electron_collision_loss_air.csv`
   - `electron_radiative_loss_air.csv`
   - `electron_total_effective_drag_air.csv`
   - `electron_ion_pair_mfp_air.csv`
   - `positron_collision_loss_air.csv`
   - `positron_effective_drag_air.csv`

2. Bremsstrahlung
   - `bremsstrahlung_mfp_air.csv`
   - `brems_photon_energy_cdf_air.csv`
   - `brems_photon_angle_cdf_air.csv`
   - Concern: the current MFP is derived as `E / radiative_loss`, while the photon-energy CDF is separately shaped. Please check whether rate times sampled photon energy reproduces the intended radiative stopping power.

3. Photon interactions and secondaries
   - `photon_interaction_mfp_air.csv`
   - `photon_channel_probabilities_air.csv`
   - `compton_recoil_energy_cdf_air.csv`
   - `compton_scatter_angle_cdf_air.csv`
   - `photoelectric_electron_energy_air.csv`
   - `pair_energy_share_cdf_air.csv`
   - `pair_angle_cdf_air.csv`

4. Elastic transport and multiple scattering
   - `electron_elastic_transport_mfp_air.csv`
   - `electron_multiple_scattering_air.csv`
   - `positron_elastic_transport_mfp_air.csv`
   - `positron_multiple_scattering_air.csv`

Known concerns from a quick local audit:

- The v3 builder appears to generate smooth ESTAR-style stopping tables from formulas instead of directly ingesting the checked-in NIST ESTAR rows.
- Compared with checked-in NIST ESTAR dry-air collision stopping power, the generated electron collision loss is roughly:
  - 0.07x at 10 keV
  - 0.35x at 100 keV
  - 0.85x at 1 MeV
  - 1.25x at 1 GeV
- XCOM photon attenuation conversion looks mechanically plausible (`cm^2/g * density_g_cm3 * 100 -> inverse meters`), but please independently check it.
- The Compton, pair-production, bremsstrahlung-energy, bremsstrahlung-angle, and elastic/multiple-scattering tables appear proxy-shaped rather than directly differential-source-derived.
- The current validators mostly check SHA256, positivity, monotonicity, bounds, and a few anchors. They do not prove physical correctness.

Please produce:

1. A ranked list of non-Moller tables most likely to be physically wrong, too approximate, or internally inconsistent.
2. For each table/process, the best recommended source or model, clearly distinguishing science-grade from engineering proxy:
   - NIST ESTAR/PSTAR where appropriate.
   - NIST XCOM for photon attenuation/channel rates.
   - Seltzer-Berger bremsstrahlung spectra or a Geant4/Penelope/Livermore-equivalent source for bremsstrahlung differential sampling.
   - EEDL/EPDL/EADL or Geant4 G4EMLOW/Livermore/Penelope data where appropriate.
   - Klein-Nishina formulas for Compton differential sampling, if preferable to tables.
   - Bethe-Heitler/Tsai/Geant4/Penelope models for pair-production energy sharing and angles, if applicable.
3. Exact formulas, unit conversions, and density scaling rules.
4. Recommended CSV schema for each upgraded table.
5. Validation checks and anchor values to add, especially:
   - source-table anchor comparisons,
   - unit-conversion tests,
   - rate-yield consistency for bremsstrahlung,
   - channel probability normalization,
   - energy conservation and kinematic bounds for all secondary samplers.
6. A migration plan that preserves the current manifest style, SHA-pinned reproducibility, and offline OLIVIA-cluster compatibility.
7. Any places where a runtime differential sampler is better than a pretabulated CDF.

Please be strict. If a table should not be used for final RREA evidence without upgrade, say that directly and explain the minimum upgrade needed.
