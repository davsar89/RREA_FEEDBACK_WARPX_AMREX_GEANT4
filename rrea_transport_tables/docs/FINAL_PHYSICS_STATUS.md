# Final physics status by process

## Accepted as source-derived final-candidate tables

- **Electron collision stopping:** direct checked-in NIST ESTAR dry-air rows, converted with `MeV cm^2/g -> eV/m` at `rho0`.
- **Electron radiative stopping anchor:** direct checked-in NIST ESTAR dry-air rows.
- **Photon component rates and charged-feedback channel probabilities:** direct checked-in XCOM dry-air rows with coherent, Compton, photoelectric, nuclear-pair, and triplet-pair components split.
- **Bremsstrahlung rate and photon-energy CDF:** generated from the same Seltzer-Berger/BREMX dry-air differential source and finite photon cutoff; rate-yield consistency is enforced.
- **Positron collision/drag and hard-Bhabha secondaries:** Bethe-Bhabha restricted positron drag with explicit hard-Bhabha electron secondaries, source-tagged v4 tables, and runtime opposite-charge electric-field work.
- **Positron annihilation rate:** free-electron two-gamma in-flight annihilation cross section times dry-air electron density; final state is runtime sampled.
- **Photoelectric secondaries:** schema-4 uses `photoelectric_subshell_cdf_air.csv` with dry-air element/shell/subshell binding energies, threshold/edge gates, and local relaxation-energy deposit accounting. The old constant-binding table is still rejected.

## Accepted as runtime sampler contracts, not CSV proxy CDFs

- **Compton final state:** sample one Klein-Nishina/bound-electron final state and derive energy, angle, recoil momentum, and directions from the same draw. The reference Python sampler is free-electron Klein-Nishina; production may use Livermore/PENELOPE for low-energy bound-electron corrections.
- **Brems angle:** use the documented Geant4/Tsai `u` distribution with isotropic azimuth, sampled at runtime and rotated to the parent direction.
- **Pair final state:** schema-4 samples a correlated invariant-mass cascade final state at runtime for nuclear and triplet channels, with nuclear recoil local deposit and triplet recoil-electron/positive-ion bookkeeping. It is not a scalar CDF and the old independent pair CDFs remain forbidden.
- **Multiple scattering:** the package includes a Highland-Lynch-Dahl sanity table only. Production transport should use a step-dependent GS/Wentzel/single-scattering model.

## Current calibrated defaults

- **Hard-Moller MFP scale:** `80.0`, used directly by the schema-4 manifest as
  the current calibrated profiled-RREA setting.
- **Electron collision-loss scale:** `0.15`, used directly by the schema-4
  manifest as the current profiled-RREA calibration.
- **Electron scattering-theta scale:** `0.5`, used directly by the schema-4
  manifest as the current profiled-RREA calibration.


## Runtime patch notes

The C++ runtime now loads schema-4 full transport as the current best available
model without a separate unlock flag. Positron transport applies electric-field
work with the opposite charge sign, uses hard-Bhabha events to create electron
secondaries, and routes below-cutoff positrons through at-rest two-gamma
annihilation instead of dropping charge or energy. Local
photon/recoil/relaxation deposits use ion-pair-weighted `W_air` bookkeeping so
energy ledgers do not multiply deposited energy twice.

## Old proxy files rejected

The validator fails if any of these files are present in `generated_tables/`:

```text
compton_recoil_energy_cdf_air.csv
compton_scatter_angle_cdf_air.csv
pair_energy_share_cdf_air.csv
pair_angle_cdf_air.csv
photoelectric_electron_energy_air.csv
electron_elastic_transport_mfp_air.csv
positron_elastic_transport_mfp_air.csv
```
