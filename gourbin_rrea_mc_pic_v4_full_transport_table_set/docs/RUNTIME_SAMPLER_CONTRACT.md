# Runtime sampler contract

## Compton

Do not sample recoil energy and scatter angle independently. A production Compton event must sample one final state and derive all final variables consistently:

```text
alpha = E_gamma / (m_e c^2)
E_gamma_prime = E_gamma / (1 + alpha * (1 - cos(theta)))
T_recoil = E_gamma - E_gamma_prime
```

The reference implementation is:

```text
scripts/runtime_reference_samplers.py::sample_compton_free_electron_kn
```

A production low-energy model may replace this with Livermore/PENELOPE bound-electron sampling, but must preserve energy/momentum coupling.

## Bremsstrahlung

The photon-energy CDF and MFP are generated from the same Seltzer-Berger/BREMX differential source. Runtime must enforce:

```text
mean(sampled_photon_energy) / brems_mfp == discrete_radiative_loss
```

Brems angle should be sampled at runtime using the Geant4/Tsai `u` distribution contract:

```text
f(u)=C*(u*exp(-a*u)+d*u*exp(-3*a*u))
a=0.625, d=27, C=9*a^2/(9+d)
theta = u * m_e c^2 / E_total
phi ~ Uniform(0, 2*pi)
```

## Pair production

The scalar pair rates are present in the XCOM-derived photon tables, split into nuclear-field and triplet/electron-field components. Final secondary generation is not a scalar CDF problem. Schema 4 now uses a correlated runtime cascade sampler instead of `pair_energy_share_cdf_air.csv` or `pair_angle_cdf_air.csv`.

Thresholds:

```text
nuclear pair: E_gamma >= 2*m_e*c^2 = 1.0219979 MeV
triplet pair: E_gamma >= 4*m_e*c^2 = 2.0439958 MeV
```

Runtime contract:

```text
1. sample the nuclear or triplet channel selected from the XCOM-derived rates,
2. sample a pair invariant mass with Bethe-Heitler-style low-mass emphasis,
3. perform gamma + target -> recoil + virtual-pair and virtual-pair -> e- + e+ as correlated Lorentz transforms,
4. create above-cutoff e- and e+ as native WarpX particles,
5. deposit below-cutoff pair electrons as low-energy mesh electrons without inventing a positive ion for nuclear pair creation,
6. for triplet conversion, create/deposit the target recoil electron and add the corresponding local positive ion,
7. deposit nuclear recoil energy locally as ion-pair source weight E_recoil/W_air.
```

## Photoelectric

Schema 4 consumes `photoelectric_subshell_cdf_air.csv`, not the old constant-binding proxy. A production photoelectric event must:

```text
1. sample one element/shell/subshell row from the conditional CDF,
2. compute photoelectron_energy = E_gamma - binding_energy,
3. create a kinetic electron when above cutoff, otherwise deposit it locally,
4. deposit relaxation_energy locally as low-energy ion-pair source weight relaxation_energy/W_air unless explicit fluorescence/Auger transport is enabled.
```

The current table is a checked-in dry-air shell-binding final-candidate model with threshold/edge gates. It is structured so it can be replaced by a fuller EPDL/EADL/G4EMLOW subshell cross-section source without changing the runtime contract.

## Positron annihilation

Use `positron_annihilation_mfp_air.csv` for the in-flight annihilation rate. At rest or below the positron transport cutoff, sample two back-to-back `m_e c^2` photons isotropically.

Reference implementation:

```text
scripts/runtime_reference_samplers.py::annihilation_cross_section_free_electron_m2
scripts/runtime_reference_samplers.py::sample_annihilation_at_rest
```

## Multiple scattering

The Highland table is a sanity contract only. The production model must be step-length and density dependent. Do not consume `theta0_per_sqrt_m_no_log` as a universal deflection table.
