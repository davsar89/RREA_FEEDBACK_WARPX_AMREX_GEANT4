# Gourbin/WarpX RREA non-Møller v4 strict final-candidate package

This package is the conservative upgrade of the earlier v4 handoff.

It is **not a drop-in v3 runtime table folder**. The old v3 runtime consumed independent proxy CDFs for Compton, pair production, photoelectric secondaries, and scattering. Those files are intentionally absent here because they were not final physics. This package instead provides:

1. source-derived scalar tables where the checked-in source data are sufficient;
2. executable Python reference samplers / runtime contracts for processes that should be sampled differentially at runtime;
3. fail-closed process status metadata for pieces that still require additional source data or runtime implementation before final RREA evidence.

## Regenerate offline

```bash
cd gourbin_non_moller_v4_final_candidate
python scripts/generate_v4_final_candidate_tables.py
python scripts/validate_v4_final_candidate_tables.py
```

Optional hard-Møller restricted-drag generation:

```bash
python scripts/generate_v4_final_candidate_tables.py \
  --hard-moller-loss-table /path/to/corrected_hard_moller_energy_loss_air.csv
python scripts/validate_v4_final_candidate_tables.py
```

The hard-Møller input must contain `energy_eV` plus one of:

```text
hard_moller_energy_loss_eV_per_m
hard_moller_loss_eV_per_m
moller_loss_eV_per_m
energy_loss_eV_per_m
loss_eV_per_m
```

Without that input, `electron_total_effective_drag_air.csv` and `electron_ion_pair_mfp_air.csv` are generated as source anchors, but are marked as requiring hard-Møller subtraction before final runtime use.

## Generated source-derived tables

```text
generated_tables/electron_collision_loss_air.csv
generated_tables/electron_radiative_loss_air.csv
generated_tables/electron_total_effective_drag_air.csv
generated_tables/electron_ion_pair_mfp_air.csv
generated_tables/photon_interaction_mfp_air.csv
generated_tables/photon_channel_probabilities_air.csv
generated_tables/bremsstrahlung_mfp_air.csv
generated_tables/brems_photon_energy_cdf_air.csv
generated_tables/positron_annihilation_mfp_air.csv
```

Important range note: the checked-in direct ESTAR extract in this package spans **10 keV to 1 GeV**. The BREMX source spans **1 keV to 10 GeV** and XCOM spans **1 keV to 100 GeV**. Do not extrapolate the ESTAR-derived electron stopping tables past 1 GeV without a direct extended ESTAR source extract.

## Runtime sampler contracts, not proxy CDFs

The following are intentionally represented as runtime model contracts rather than old-style independent scalar CDFs:

```text
generated_tables/compton_final_state_model_air.csv
generated_tables/pair_final_state_model_air.csv
generated_tables/photoelectric_secondary_model_air.csv
generated_tables/brems_photon_angle_model_air.csv
generated_tables/electron_multiple_scattering_model_air.csv
generated_tables/positron_multiple_scattering_model_air.csv
scripts/runtime_reference_samplers.py
```

The files below must **not** be reintroduced as final physics unless regenerated from a correlated differential source model:

```text
compton_recoil_energy_cdf_air.csv
compton_scatter_angle_cdf_air.csv
pair_energy_share_cdf_air.csv
pair_angle_cdf_air.csv
photoelectric_electron_energy_air.csv
electron_elastic_transport_mfp_air.csv
positron_elastic_transport_mfp_air.csv
```

## Validation status

Current validation report:

```text
validation/validation_report.v4_strict_final_candidate.json
```

The current generated package passes the strict source/table/runtime-smoke checks:

```text
brems_rate_yield_max_relative_error ~ 5.6e-13
photon_channel_probability_max_abs_error ~ 8.7e-14
old proxy files absent: true
runtime sampler kinematic smoke tests: pass
```

The validator also confirms that non-final gates remain fail-closed rather than being mislabeled as production physics.

## Density scaling

Reference density:

```text
rho0 = 0.00120479 g/cm^3 = 1.20479 kg/m^3
```

For density `rho`:

```text
stopping_eV_per_m(rho) = stopping_eV_per_m(rho0) * rho/rho0
inverse_m(rho)         = inverse_m(rho0)         * rho/rho0
mfp_m(rho)             = mfp_m(rho0)             / (rho/rho0)
```

Multiple scattering must be computed at runtime because it depends on step length:

```text
theta0 ∝ sqrt((rho/rho0) * step_m / X0_m_stp)
```

For high-energy density-effect-sensitive runs, recompute the density effect rather than relying purely on linear scaling.

## What remains not final

The package is strict about this:

- `photoelectric_secondaries`: XCOM gives total rate, but shell/subshell photoelectron sampling still needs EPDL/EADL/G4EMLOW shell probabilities and binding energies.
- `pair_final_state`: XCOM gives pair rates, but final secondaries need a correlated Bethe-Heitler/PENELOPE/Geant4-5D sampler.
- `positron_collision_drag`: no positron-specific stopping source is included, so the old scaled-electron positron drag remains rejected.
- `elastic_multiple_scattering`: the Highland table is a sanity contract only; final low-energy e± transport needs Goudsmit-Saunderson/Wentzel/single-scattering or a validated equivalent.

See `generated_tables/process_status.csv` and `docs/FINAL_PHYSICS_STATUS.md` for the process-by-process gate status.
