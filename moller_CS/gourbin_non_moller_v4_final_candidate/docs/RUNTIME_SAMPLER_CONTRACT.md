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

The scalar pair rates are present in the XCOM-derived photon tables, split into nuclear-field and triplet/electron-field components. Final secondary generation is not a scalar CDF problem. Production must use a correlated model such as Bethe-Heitler/PENELOPE/Geant4 5D or a validated equivalent.

Thresholds:

```text
nuclear pair: E_gamma >= 2*m_e*c^2 = 1.0219979 MeV
triplet pair: E_gamma >= 4*m_e*c^2 = 2.0439958 MeV
```

## Photoelectric

XCOM supplies total photoelectric absorption rates. Final photoelectron sampling requires element and subshell selection, binding energy subtraction, and a relaxation policy. A constant effective binding energy is not accepted as final physics.

## Positron annihilation

Use `positron_annihilation_mfp_air.csv` for the in-flight annihilation rate. At rest or below the positron transport cutoff, sample two back-to-back `m_e c^2` photons isotropically.

Reference implementation:

```text
scripts/runtime_reference_samplers.py::annihilation_cross_section_free_electron_m2
scripts/runtime_reference_samplers.py::sample_annihilation_at_rest
```

## Multiple scattering

The Highland table is a sanity contract only. The production model must be step-length and density dependent. Do not consume `theta0_per_sqrt_m_no_log` as a universal deflection table.
