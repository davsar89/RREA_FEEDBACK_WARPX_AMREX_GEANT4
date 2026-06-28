## Bottom line

I would **not use the current non-Møller table set for final RREA evidence**. The corrected hard-Møller tables can remain in scope, but the remaining non-Møller set should be treated as an engineering/prototyping table set until upgraded.

The strongest finding is an internal bremsstrahlung contradiction: the current brems MFP is built as `E / radiative_loss`, but the sampled photon-energy CDF has a mean photon fraction of only **0.04624696 E**. Since the runtime subtracts only sampled photons during photon-feedback transport, the discrete brems process deposits/emits only **4.62% of the intended radiative stopping power**, under-radiating by about **21.6×**. At 1 MeV, for example, the current radiative loss table gives about **3449 eV/m**, while the event rate times sampled photon energy gives only about **160 eV/m**.

The XCOM photon attenuation conversion is the best part of the current set: the unit conversion is mechanically correct. Its main problems are channel granularity, interpolation/edge handling, and the fact that XCOM rates do not provide differential secondary distributions. NIST XCOM provides component attenuation coefficients over 1 keV–100 GeV, including incoherent scattering, coherent scattering, photoelectric absorption, and pair production in nuclear/electron fields; its interpolation guidance also treats absorption edges and pair thresholds specially. ([NIST][1])

---

## 1. Ranked non-Møller table risk list

| Rank | Tables/process                                                                                                                                                                                                       | Verdict                                                              | Main evidence                                                                                                                                                                                                                                                                                           | Minimum upgrade before final evidence                                                                                                                                                                                                                          |
| ---: | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
|    1 | `bremsstrahlung_mfp_air.csv`, `brems_photon_energy_cdf_air.csv`, `brems_photon_angle_cdf_air.csv`                                                                                                                    | **Critical: internally inconsistent**                                | MFP is `E / S_rad`, but sampled mean photon energy is only 0.04625 E, so rate × yield gives only 4.62% of radiative stopping. CDF starts at 10 keV while rate table starts at 1 keV. Angle CDF is a proxy and independent of sampled photon energy.                                                     | Rebuild from Seltzer–Berger/G4EMLOW or equivalent differential brems data with the same photon cutoff used by runtime; validate `mean_photon_energy / mfp = discrete_radiative_loss`.                                                                          |
|    2 | `electron_collision_loss_air.csv`, `electron_radiative_loss_air.csv`, `electron_total_effective_drag_air.csv`, `electron_ion_pair_mfp_air.csv`, `positron_collision_loss_air.csv`, `positron_effective_drag_air.csv` | **Critical: source mismatch and cutoff inconsistency**               | Builder generates smooth formula tables, not direct checked-in ESTAR rows. Current electron collision loss is about 0.0717× NIST at 10 keV, 0.354× at 100 keV, 0.852× at 1 MeV, and 1.251× at 1 GeV. Positron loss is a simple scale of electron loss.                                                  | Directly ingest ESTAR/ICRU-style electron stopping rows; derive restricted continuous loss by subtracting explicit hard-Møller loss and explicit brems loss above cutoff. Replace positron scale factors with positron-specific stopping and add annihilation. |
|    3 | `compton_recoil_energy_cdf_air.csv`, `compton_scatter_angle_cdf_air.csv`                                                                                                                                             | **Critical: kinematically inconsistent**                             | Energy and angle are sampled with independent RNG channels. Exact Compton kinematics require recoil energy and scatter angle to be coupled. Table same-`u` energy/angle consistency ratio ranges roughly **0.132–12.8**. Runtime also launches the recoil electron along the incoming photon direction. | Replace separate CDFs with a runtime Klein–Nishina or bound-electron Compton sampler that derives scattered photon energy, recoil energy, and directions from one final-state draw.                                                                            |
|    4 | `electron_elastic_transport_mfp_air.csv`, `electron_multiple_scattering_air.csv`, `positron_elastic_transport_mfp_air.csv`, `positron_multiple_scattering_air.csv`                                                   | **Critical/high: proxy transport**                                   | MFPs and angular coefficients are simple formulas. The current MeV-scale multiple-scattering coefficients are far below Highland-style dry-air sanity estimates. Runtime applies only one projected RZ-plane Gaussian deflection, not a full azimuthal angular distribution.                            | Use Goudsmit–Saunderson/Wentzel/single-scattering source models, or at least a step-dependent Highland–Lynch–Dahl engineering model for MeV+ transport.                                                                                                        |
|    5 | `pair_energy_share_cdf_air.csv`, `pair_angle_cdf_air.csv`                                                                                                                                                            | **High: proxy final state**                                          | Pair rate comes from XCOM-like total pair attenuation, but final-state energy share is an energy-independent sinusoid and angle is an independent proxy. Nuclear-field and electron-field/triplet pair production are lumped.                                                                           | Split nuclear pair and triplet pair channels; use Bethe–Heitler/PENELOPE/Geant4-style correlated final-state sampling.                                                                                                                                         |
|    6 | `photoelectric_electron_energy_air.csv`                                                                                                                                                                              | **High at low photon energy; proxy**                                 | Uses `Eγ - 520 eV` for all dry-air photoelectric events. Real dry air requires element/shell/subshell selection and binding edges.                                                                                                                                                                      | Replace with shell/subshell cross-section probabilities and binding energies; optionally deposit relaxation locally if below cutoff.                                                                                                                           |
|    7 | `photon_interaction_mfp_air.csv`, `photon_channel_probabilities_air.csv`                                                                                                                                             | **Moderate: rate conversion is plausible, but schema is incomplete** | Conversion from XCOM mass attenuation to inverse meters is correct. Current channel table sums to 1 and pair is zero below threshold, but pair nuclear/electron fields are lumped and coherent scattering policy is implicit.                                                                           | Keep XCOM-derived rates as provisional source-grade rate basis, but split components, preserve XCOM edge/threshold interpolation, and derive probabilities from inverse-length components.                                                                     |
|    8 | Positron annihilation, not currently represented as a table/process                                                                                                                                                  | **Missing process**                                                  | Pair production can create positrons, but the current positron runtime only applies drag and scattering until cutoff; no in-flight or at-rest annihilation feedback photons are modeled.                                                                                                                | Add positron annihilation MFP/final-state sampler, at least at-rest two-photon and in-flight two-photon models.                                                                                                                                                |

---

## 2. Recommended source/model by process

### Electron stopping, drag, and ion-pair yield

**Science-grade:** direct NIST ESTAR/ICRU-style electron mass stopping powers for dry air, ingested as rows, not regenerated by smooth formulas. NIST ESTAR covers electron stopping powers, density-effect parameters, ranges, and radiation yields over 0.001–10000 MeV; its methods page gives typical uncertainty guidance and explicitly distinguishes collision and radiative stopping power regimes. ([NIST][2])

For photon-feedback transport, the important table is not merely unrestricted ESTAR collision stopping. The continuous electron drag must be a **restricted** expectation:

[
S_{\rm cont,e}(E)
=================

## S_{\rm coll,unres}(E)

S_{\rm hardMoller,explicit}(E;T_{\rm cut})
+
S_{\rm rad,soft}(E;k<k_{\rm cut})
]

where the hard-Møller explicit loss table is the corrected table already accepted in scope, and `S_rad,soft` is zero only if all radiative loss is represented by explicit brems photons.

**Engineering proxy:** direct interpolation of checked-in ESTAR rows, with explicit source anchors. The current analytic formula should not be used as the final source.

**Positrons:** do not scale electron stopping by fixed factors. Use a positron-specific transport model such as Geant4/PENELOPE/EGSnrc-style Bhabha ionization, positron bremsstrahlung, and annihilation. Geant4’s electromagnetic manual explicitly includes electron/positron ionization, bremsstrahlung, and positron-electron annihilation processes, with sampling sections for final states. ([Geant4][3])

### Bremsstrahlung

**Science-grade:** Seltzer–Berger differential bremsstrahlung spectra, preferably the G4EMLOW/OpenMC BREMX-style source already present in the bundle. Geant4’s Seltzer–Berger brems model treats photons above a threshold as discrete production and soft photons below threshold as continuous energy loss; its restricted cross section and restricted energy loss are obtained by integration, which is exactly the consistency property this table set currently lacks. ([Geant4][4])

**Engineering proxy:** use ESTAR radiative stopping only as an integral anchor, then choose a brems energy CDF whose mean is explicitly used to set the event rate:

[
\lambda_{\rm brem}(E)=
\frac{\langle k\rangle(E)}{S_{\rm rad,target}(E)}
]

This can make energy accounting consistent, but it is still not a differential-source-derived brems model.

### Photon interaction rates and channel probabilities

**Science-grade:** NIST XCOM component mass attenuation coefficients for dry air, converted to inverse meters at the reference density. Use incoherent/Compton, photoelectric, pair nuclear, pair electron/triplet, and optionally coherent/Rayleigh as separate components. XCOM includes coherent scattering, incoherent scattering, photoelectric absorption, and pair production components; reciprocals of interaction coefficients are mean free paths, but XCOM is an attenuation database, not a secondary generator. ([NIST][1])

**Engineering proxy:** current XCOM-derived photon MFP/channel probabilities are acceptable as provisional rate tables if coherent scattering is intentionally ignored for charged feedback. That policy must be explicit: omitting Rayleigh is acceptable for charged-secondary production, but not equivalent to full photon transport.

### Compton secondaries

**Science-grade:** runtime sampling from Klein–Nishina with bound-electron corrections using EPDL/Livermore/PENELOPE if low-energy accuracy matters. Geant4’s Compton models include cross section, final-state sampling, photon-energy sampling, final-state kinematics, and atomic-shell effects. ([Geant4][5])

**Engineering proxy:** free-electron Klein–Nishina sampling is acceptable above roughly tens to hundreds of keV if shell/binding corrections are not important. The current independent recoil-energy and scatter-angle CDFs are not acceptable.

### Photoelectric secondaries

**Science-grade:** element/subshell photoelectric cross sections from EPICS/EPDL/EADL or Geant4 Livermore/PENELOPE. The final photoelectron kinetic energy is the incident photon energy minus the selected shell binding energy, and the shell is selected by relative shell cross sections; atomic relaxation should be emitted or deposited consistently with the low-energy cutoff. ([Geant4][6])

**Engineering proxy:** a constant effective binding energy can be used only far above air K-edges and only if relaxation products are below the simulation cutoff. It is not adequate for low-energy photon feedback.

### Pair production

**Science-grade:** separate nuclear-field pair production and electron-field/triplet production. NIST/XCOM interpolation treats nuclear-pair and electron-field thresholds separately at 1.022 MeV and 2.044 MeV, respectively. Geant4’s 5D Bethe–Heitler model generates a correlated final state with recoil momentum and direction, rather than independent energy/angle proxies. ([NIST][7])

**Engineering proxy:** a screened Bethe–Heitler energy-share sampler with random azimuth and energy/momentum checks can be used for high-energy sensitivity studies, but final evidence should use a correlated model.

### Elastic transport and multiple scattering

**Science-grade:** Goudsmit–Saunderson for low/intermediate-energy e±, Wentzel/single-scattering tails for large deflections, or a validated Geant4/PENELOPE/EGSnrc equivalent. Geant4 describes electron/positron elastic scattering as important, especially because elastic cross sections are large at low energy, and defines transport mean free paths through angular integrals over differential cross sections. ([Geant4][8])

**Engineering proxy:** Highland–Lynch–Dahl projected RMS scattering from radiation length can be used as a MeV+ sanity model, but it is step-size dependent and not sufficient for low-energy electron backscatter. PDG-style dry-air material tables give dry-air radiation length about **36.62 g/cm²**, or about **304 m** at the bundle’s dry-air density. ([Kek][9])

---

## 3. Exact formulas, conversions, and density scaling

Let the bundle reference density be

[
\rho_0 = 0.00120479 \ {\rm g/cm^3}
= 1.20479 \ {\rm kg/m^3}
]

and let

[
\eta=\rho/\rho_0 .
]

### ESTAR stopping conversion

For mass stopping power (S_m(E)) in MeV cm²/g:

[
S_{\rm eV/m}(E;\rho_0)
======================

S_m(E)
\cdot 10^6 \frac{\rm eV}{\rm MeV}
\cdot 100 \frac{\rm cm}{\rm m}
\cdot \rho_0
============

S_m(E)\cdot 120479 .
]

At another density, for a fixed mass-stopping table:

[
S_{\rm eV/m}(E;\rho) = \eta S_{\rm eV/m}(E;\rho_0).
]

Caveat: the collision stopping density-effect correction is itself density dependent. For large atmospheric-density excursions or high-energy density-effect-sensitive runs, recompute the density effect instead of blindly applying linear density scaling.

CSDA range conversion:

[
R_{\rm m}
=========

\frac{R_{\rm g/cm^2}}{\rho_{\rm g/cm^3}}\cdot \frac{1}{100}.
]

### XCOM attenuation conversion

For a photon mass attenuation or interaction coefficient ((\mu/\rho)_i) in cm²/g:

[
\mu_i(E;\rho_0) \ [{\rm m^{-1}}]
================================

(\mu/\rho)_i(E)
\cdot \rho_0
\cdot 100
=========

(\mu/\rho)_i(E)\cdot 0.120479 .
]

Then:

[
\lambda_i(E;\rho_0)=\frac{1}{\mu_i(E;\rho_0)},
\qquad
\mu_i(E;\rho)=\eta\mu_i(E;\rho_0),
\qquad
\lambda_i(E;\rho)=\frac{\lambda_i(E;\rho_0)}{\eta}.
]

For charged-feedback photon interactions excluding coherent/Rayleigh:

[
\mu_{\rm charged}
=================

\mu_{\rm incoh}
+
\mu_{\rm photo}
+
\mu_{\rm pair,nuclear}
+
\mu_{\rm pair,electron}.
]

Channel probabilities should be derived from inverse lengths, not stored independently as unrelated values:

[
p_i(E)=\frac{\mu_i(E)}{\sum_j \mu_j(E)}.
]

### Ion-pair yield

If the ion-pair table is an event-spacing representation:

[
N_{\rm ion}(E) \ [{\rm pairs/m}]
================================

\frac{S_{\rm ion}(E)}{W_{\rm air}},
\qquad
\lambda_{\rm ion}(E)
====================

# \frac{1}{N_{\rm ion}(E)}

\frac{W_{\rm air}}{S_{\rm ion}(E)}.
]

Use (W_{\rm air}=33.97) eV only with a clearly defined loss basis. For the photon-feedback runtime, (S_{\rm ion}) should be the restricted continuous collision loss after subtracting explicit hard-Møller energy loss, not an unrestricted analytic collision formula.

### Bremsstrahlung differential source

Using the BREMX header convention in the bundle:

[
B_Z(T,\kappa)
=============

\frac{\beta^2}{Z^2}\kappa\frac{d\sigma_Z}{d\kappa}
\quad [{\rm mb}],
]

so

[
\frac{d\sigma_Z}{d\kappa}
=========================

\frac{Z^2}{\beta^2}
\frac{B_Z(T,\kappa)}{\kappa}
\cdot 10^{-31}
\quad [{\rm m^2}],
]

where (1,{\rm mb}=10^{-31},{\rm m^2}), (T) is incident electron kinetic energy, and (\kappa=k/T).

For element (Z) with weight fraction (w_Z), atomic weight (A_Z), and density (\rho) in kg/m³:

[
n_Z = \frac{\rho w_Z}{A_Z\times 10^{-3}}\ N_A
\quad [{\rm atoms/m^3}].
]

Then:

[
\frac{d\Sigma_{\rm brem}}{d\kappa}
==================================

\sum_Z n_Z \frac{d\sigma_Z}{d\kappa}
\quad [{\rm m^{-1}}],
]

[
\mu_{\rm brem}(T;k_{\rm cut})
=============================

\int_{\kappa_{\min}}^{\kappa_{\max}}
\frac{d\Sigma_{\rm brem}}{d\kappa}\ d\kappa,
\qquad
\lambda_{\rm brem}=1/\mu_{\rm brem},
]

[
S_{\rm rad,disc}(T;k_{\rm cut})
===============================

T_{\rm eV}
\int_{\kappa_{\min}}^{\kappa_{\max}}
\kappa
\frac{d\Sigma_{\rm brem}}{d\kappa}\ d\kappa
\quad [{\rm eV/m}].
]

The inverse CDF must be built from the same differential source:

[
F(\kappa\mid T)
===============

\frac{1}{\mu_{\rm brem}}
\int_{\kappa_{\min}}^{\kappa}
\frac{d\Sigma_{\rm brem}}{d\kappa'}\ d\kappa'.
]

The validator must enforce:

[
\frac{\langle k\rangle}{\lambda_{\rm brem}}
===========================================

S_{\rm rad,disc},
\qquad
\langle k\rangle
================

T_{\rm eV}
\int \kappa f(\kappa)\ d\kappa .
]

### Compton kinematics

For incident photon energy (E), electron rest energy (m_ec^2=510998.95) eV, (\alpha=E/(m_ec^2)), and (\mu=\cos\theta):

[
E'=\frac{E}{1+\alpha(1-\mu)},
]

[
T_e=E-E'
========

E\frac{\alpha(1-\mu)}{1+\alpha(1-\mu)},
]

[
T_{\max}=E\frac{2\alpha}{1+2\alpha}.
]

A final-state sampler may sample (\mu) or (E'), but it must derive the other variables from the same draw. Separate recoil and angle CDFs are not physically valid.

### Photoelectric

For selected element (Z) and subshell (s):

[
P(Z,s\mid E)
============

\frac{n_Z\sigma_{Z,s}^{\rm pe}(E)}
{\sum_{Z',s'} n_{Z'}\sigma_{Z',s'}^{\rm pe}(E)},
]

[
T_e = E_\gamma - B_{Z,s}.
]

If (T_e<0), that shell is kinematically forbidden. Relaxation energy (B_{Z,s}) must either be emitted as fluorescence/Auger secondaries or deposited locally according to the low-energy cutoff policy.

### Pair production

For nuclear-field pair production:

[
E_\gamma \ge 2m_ec^2=1.0219979\ {\rm MeV},
]

[
T_{e^-}+T_{e^+}+T_{\rm recoil}
==============================

E_\gamma - 2m_ec^2 .
]

For electron-field/triplet production:

[
E_\gamma \ge 4m_ec^2=2.0439958\ {\rm MeV},
]

and a recoil electron must be part of the final-state energy/momentum accounting.

### Multiple scattering

For an engineering sanity check, the Highland–Lynch–Dahl projected RMS is:

[
\theta_0
========

\frac{13.6\ {\rm MeV}}{\beta pc}
z\sqrt{\frac{x}{X_0}}
\left[1+0.038\ln\left(\frac{x}{X_0}\right)\right].
]

Because this depends on step length (x), it should be computed at runtime, not frozen as a universal energy-only table. A table may store (X_0), (\beta pc), or model parameters, but not the full step-dependent scattering outcome.

---

## 4. Recommended upgraded CSV schemas

These schemas preserve the manifest/CSV style while adding enough provenance and physics accounting. Existing runtime loaders can ignore extra columns only if they load by named columns; otherwise add a manifest schema bump.

### Electron stopping and drag

`electron_collision_loss_air.csv`

```text
energy_eV,
collision_mass_stopping_MeV_cm2_g,
collision_loss_eV_per_m_stp,
density_effect_delta,
source_energy_MeV,
source_row_id
```

`electron_radiative_loss_air.csv`

```text
energy_eV,
radiative_mass_stopping_MeV_cm2_g,
radiative_loss_total_eV_per_m_stp,
source_energy_MeV,
source_row_id
```

`electron_total_effective_drag_air.csv`

```text
energy_eV,
collision_loss_unrestricted_eV_per_m_stp,
hard_moller_explicit_loss_eV_per_m_stp,
collision_loss_restricted_eV_per_m_stp,
brems_discrete_loss_eV_per_m_stp,
brems_soft_continuous_loss_eV_per_m_stp,
effective_drag_expectation_eV_per_m_stp
```

`electron_ion_pair_mfp_air.csv`

```text
energy_eV,
w_air_eV,
ionization_loss_basis,
ion_pair_yield_per_m_stp,
ion_pair_mfp_m_stp
```

### Positron stopping and annihilation

`positron_collision_loss_air.csv`

```text
energy_eV,
positron_collision_mass_stopping_MeV_cm2_g,
positron_collision_loss_eV_per_m_stp,
model,
source_row_id
```

`positron_effective_drag_air.csv`

```text
energy_eV,
positron_collision_loss_eV_per_m_stp,
positron_brems_soft_loss_eV_per_m_stp,
positron_annihilation_expected_loss_eV_per_m_stp,
positron_effective_drag_eV_per_m_stp
```

Add `positron_annihilation_mfp_air.csv`

```text
kinetic_energy_eV,
annihilation_inverse_m_stp,
annihilation_mfp_m_stp,
model
```

### Bremsstrahlung

`bremsstrahlung_mfp_air.csv`

```text
primary_energy_eV,
photon_cutoff_eV,
photon_cutoff_fraction,
brems_inverse_m_stp,
brems_mfp_m_stp,
mean_photon_energy_eV,
discrete_radiative_loss_eV_per_m_stp,
soft_continuous_radiative_loss_eV_per_m_stp,
source_model
```

`brems_photon_energy_cdf_air.csv`

```text
primary_energy_eV,
photon_cutoff_eV,
cdf_u,
photon_energy_eV,
photon_fraction
```

Require `cdf_u=0` and `cdf_u=1` rows for every primary energy.

`brems_photon_angle_cdf_air.csv`

```text
primary_energy_eV,
photon_fraction,
cdf_u,
cos_theta
```

Brems angle should be conditional on photon energy/fraction. If using a runtime Tsai/Seltzer–Berger angle model, this table can be replaced by model parameters.

### Photon rates and channel probabilities

`photon_interaction_mfp_air.csv`

```text
energy_eV,
coherent_inverse_m_stp,
compton_inverse_m_stp,
photoelectric_inverse_m_stp,
pair_nuclear_inverse_m_stp,
pair_electron_triplet_inverse_m_stp,
total_charged_feedback_inverse_m_stp,
total_with_coherent_inverse_m_stp,
photon_mfp_m_stp
```

`photon_channel_probabilities_air.csv`

```text
energy_eV,
p_rayleigh,
p_compton,
p_photoelectric,
p_pair_nuclear,
p_pair_triplet,
p_sum_charged_feedback
```

Prefer deriving probabilities at load time from inverse lengths, but if storing probabilities, validate them against the rate table.

### Compton

Do not keep separate recoil-energy and scatter-angle CDFs for final evidence. Replace with either a runtime sampler or one coupled table:

`compton_final_state_cdf_air.csv`

```text
primary_energy_eV,
cdf_u,
cos_theta,
scattered_photon_energy_eV,
recoil_electron_energy_eV
```

Even this table is only a coupled inverse CDF for a free-electron model. For bound-electron physics, prefer runtime Livermore/PENELOPE sampling.

### Photoelectric

Replace `photoelectric_electron_energy_air.csv` with:

`photoelectric_subshell_air.csv`

```text
energy_eV,
element_Z,
shell_id,
subshell_binding_eV,
subshell_inverse_m_stp,
subshell_probability,
relaxation_policy
```

The runtime computes:

```text
photoelectron_energy_eV = energy_eV - subshell_binding_eV
```

### Pair production

Replace independent share/angle tables with either runtime sampling or:

`pair_channel_probabilities_air.csv`

```text
energy_eV,
pair_nuclear_inverse_m_stp,
pair_triplet_inverse_m_stp,
p_pair_nuclear,
p_pair_triplet
```

`pair_final_state_cdf_air.csv`

```text
primary_energy_eV,
channel,
cdf_u,
electron_kinetic_energy_eV,
positron_kinetic_energy_eV,
recoil_kinetic_energy_eV,
cos_theta_electron,
cos_theta_positron,
azimuth_correlation_parameter
```

A high-dimensional correlated sampler is much better than independent scalar CDFs.

### Elastic and multiple scattering

`electron_elastic_transport_mfp_air.csv`

```text
energy_eV,
lambda1_transport_mfp_m_stp,
lambda2_transport_mfp_m_stp,
single_scattering_mfp_m_stp,
model,
source_id
```

`electron_multiple_scattering_air.csv`

```text
energy_eV,
beta,
pc_MeV,
radiation_length_m_stp,
theta0_per_sqrt_m_no_log,
model,
validity_note
```

Use equivalent positron schemas for `positron_elastic_transport_mfp_air.csv` and `positron_multiple_scattering_air.csv`.

---

## 5. Validation checks and anchor values to add

### Source/provenance validators

Add hard failures for:

1. Every table has a manifest source path and SHA256.
2. The builder proves it ingested the intended raw source rows, not just generated formulas.
3. Raw source row counts match metadata: ESTAR/XCOM/BREMX rows and energy ranges.
4. `source_status` cannot be `reviewed_for_final_candidate` unless physics validators pass.
5. Table energy ranges match runtime process ranges. Current brems fails this because MFP starts at 1 keV while brems CDF starts at 10 keV.

### ESTAR stopping anchors

Using the checked-in dry-air NIST ESTAR reference and (\rho_0=0.00120479\ {\rm g/cm^3}), the conversion factor is:

[
1\ {\rm MeV,cm^2/g} \rightarrow 120479\ {\rm eV/m}.
]

Add anchors such as:

|  Energy | NIST collision loss | Current generated ratio | NIST radiative loss | Current generated ratio |
| ------: | ------------------: | ----------------------: | ------------------: | ----------------------: |
|  10 keV |   2.37946025e6 eV/m |                 0.07166 |   4.69506663e2 eV/m |                 0.10266 |
| 100 keV |   4.37700207e5 eV/m |                 0.35418 |   5.08662338e2 eV/m |                 0.80625 |
|   1 MeV |   2.00115619e5 eV/m |                 0.85206 |   1.53128809e3 eV/m |                 2.25238 |
|   1 GeV |   3.22160846e5 eV/m |                 1.25091 |   3.18787434e6 eV/m |                 0.58852 |

The upgraded table should match source rows within interpolation/rounding tolerance, not within order-unity tolerances.

### XCOM conversion anchors

Validate the formula:

[
\mu_i[{\rm m^{-1}}]=(\mu/\rho)_i[{\rm cm^2/g}]\cdot0.120479.
]

For the current charged-feedback total excluding coherent scattering, useful smoke anchors are:

| Photon energy | Current MFP | Dominant channel   |
| ------------: | ----------: | ------------------ |
|         1 keV | 2.3024e-3 m | photoelectric      |
|        10 keV |    1.6947 m | photoelectric      |
|       100 keV |   55.7637 m | Compton            |
|         1 MeV |   130.663 m | Compton            |
|        10 MeV |   405.942 m | mixed Compton/pair |
|         1 GeV |   417.008 m | pair               |

Also validate:

[
p_{\rm pair,nuclear}=0 \quad E<1.022\ {\rm MeV}
]

[
p_{\rm pair,triplet}=0 \quad E<2.044\ {\rm MeV}
]

and ensure interpolation never creates nonzero pair probability below threshold.

### Brems rate-yield validator

For every primary-energy group:

1. Integrate the inverse CDF to get (\langle k\rangle).
2. Read `brems_mfp_m`.
3. Compute:

[
S_{\rm implied}=\frac{\langle k\rangle}{\lambda_{\rm brem}}.
]

4. Compare to `discrete_radiative_loss_eV_per_m_stp`.

The current table gives:

[
\frac{S_{\rm implied}}{S_{\rm rad,current}}=0.04624696
]

nearly independent of energy, so it should fail.

Add Seltzer–Berger finite-(\kappa) shape anchors from the checked-in BREMX mixture table. For the bundle’s finite grid beginning at (\kappa=0.05), the number-weighted mean (\kappa) is approximately:

| Electron energy | Mean κ over checked-in finite grid |
| --------------: | ---------------------------------: |
|           1 MeV |                           0.188799 |
|          10 MeV |                           0.219507 |
|         100 MeV |                           0.257766 |
|           1 GeV |                           0.274715 |
|          10 GeV |                           0.278996 |

Do not hard-code those values blindly if the photon cutoff changes; recompute them from the source grid and cutoff.

### CDF validators

For every conditional CDF:

1. Each primary group must include `cdf_u=0` and `cdf_u=1`.
2. Primary energy range must cover the corresponding process-rate table.
3. Values must be monotone in the correct variable.
4. Values must satisfy kinematic bounds:

   * brems: (k_{\rm cut}\le k < E)
   * Compton: (0\le T_e\le T_{\max})
   * pair: (0\le T_{e^-}+T_{e^+}\le E-2m_ec^2)
   * photoelectric: (0\le T_e=E-B_s)

### Compton validator

If any table stores Compton final states, enforce:

[
E'=\frac{E}{1+\alpha(1-\mu)},
\qquad
T_e=E-E'.
]

A coupled row must satisfy this within tolerance. Separate `compton_recoil_energy_cdf_air.csv` and `compton_scatter_angle_cdf_air.csv` should be rejected for final-evidence manifests.

### Pair-production validators

1. Split nuclear and triplet thresholds.
2. Validate energy conservation per event row.
3. Validate momentum bounds or use a runtime model that guarantees them.
4. Validate electron/positron angular distributions are not sampled independently of energy share unless the model explicitly supports that approximation.

### Multiple-scattering sanity anchors

Using dry-air (X_0\approx36.62\ {\rm g/cm^2}) and the bundle density, (X_0\approx304) m. A no-log Highland coefficient per (\sqrt{\rm m}) is roughly:

| Electron kinetic energy | Engineering θ coefficient |
| ----------------------: | ------------------------: |
|                   1 MeV |              0.583 rad/√m |
|                  10 MeV |             0.0744 rad/√m |
|                 100 MeV |            0.00776 rad/√m |
|                   1 GeV |            7.80e-4 rad/√m |

Current table values are much smaller at MeV–100 MeV scales, so a sanity validator should flag them. The exact production validator should compare against the chosen scattering model, not just these rough anchors.

### Runtime-consumer validators

Add small deterministic runtime tests:

1. Brems: fixed RNG stream, sample many photons, verify sample mean × event rate matches table loss.
2. Compton: sampled angle and energy conserve energy/momentum.
3. Pair: sampled pair conserves energy and respects thresholds.
4. Photon channels: probabilities sum to 1 after interpolation.
5. Density scaling: MFP halves when density doubles; stopping doubles when density doubles; scattering RMS scales as (\sqrt{\eta \Delta s}).
6. Azimuth: angle samplers produce uniform azimuth, not deterministic RZ-plane deflection.

---

## 6. Migration plan preserving manifest style and offline OLIVIA compatibility

1. **Freeze the current corrected-Møller bundle as `v3_moller_corrected_proxy_nonmoller`.** Do not label non-Møller `source_status` as final-candidate physics. Mark most non-Møller tables as `engineering_proxy_not_for_final_evidence`; allow XCOM photon rates as `source_converted_provisional`.

2. **Create a new manifest schema version, e.g. `schema_version: 4`.** Keep the existing style: table list, paths, SHA256, interpolation mode, units, extrapolation policy, density scaling, and source files. Add:

   ```json
   "physics_validation_status": "failed|proxy|validated",
   "source_kind": "nist_estar_direct|nist_xcom_direct|seltzer_berger_bremx|epdl|model_runtime",
   "generator_sha256": "...",
   "generation_config_sha256": "...",
   "cutoffs": {
     "hard_moller_secondary_threshold_eV": 100000,
     "brems_photon_cutoff_eV": "...",
     "low_energy_cutoff_eV": "..."
   }
   ```

3. **Check in raw source artifacts for offline use.** Include the raw ESTAR dry-air extract, XCOM dry-air extract, BREMX/G4EMLOW source, EPICS/EPDL/EADL shell data, and any material constants. Fetch scripts may exist, but OLIVIA validation and generation must run with `--offline` and no network.

4. **Replace the v3 builder with a deterministic source-ingestion builder.** It should fail if a source file is missing or if row counts/hash values do not match metadata. It should never silently substitute smooth formulas.

5. **Generate scalar rates before CDFs.** Brems, Compton, pair, and photoelectric CDFs/samplers must be tied to the same component rates used by MFP/channel tables.

6. **Upgrade native runtime in parallel with table schemas.** The runtime changes are not optional for Compton, pair, azimuth, and multiple scattering. Otherwise better tables will still be consumed incorrectly.

7. **Add CI/OLIVIA validation targets.**

   ```bash
   python scripts/build_non_moller_v4_tables.py --offline
   python scripts/validate_non_moller_v4_tables.py --manifest manifest.rrea_mc_pic_v4.json
   python scripts/run_runtime_physics_smoke_tests.py --offline
   sha256sum --check SHA256SUMS
   ```

8. **Evidence gate:** RREA production evidence should require:

   * manifest SHA pinned,
   * source SHAs pinned,
   * generator SHA pinned,
   * physics validators passed,
   * runtime sampler tests passed,
   * old proxy tables absent or explicitly disabled.

---

## 7. Places where runtime differential sampling is better than pretabulated CDFs

Use runtime differential sampling for:

1. **Compton scattering.** The final state is low-dimensional and tightly kinematic. Runtime Klein–Nishina/Livermore/PENELOPE sampling is simpler and safer than separate recoil and angle CDFs.

2. **Pair production final states.** Energy share, angles, recoil, and nuclear/triplet channel are correlated. A runtime 5D Bethe–Heitler/PENELOPE sampler is better than independent scalar CDFs.

3. **Multiple scattering.** Step length, density, displacement, path-length correction, and angular tails are runtime quantities. Tables should store model parameters or transport MFPs, not final angular draws.

4. **Positron annihilation.** At-rest and in-flight final states are simple enough to sample directly and should not be represented by a coarse CDF.

5. **Brems angle.** Brems photon energy can reasonably be a pretabulated inverse CDF from Seltzer–Berger, but the angle should be sampled conditional on photon energy with random azimuth. A runtime angular sampler is preferable.

Pretabulation remains appropriate for:

* ESTAR/XCOM scalar rate tables,
* brems photon-energy inverse CDFs if derived from the same differential source and cutoff,
* photoelectric shell probabilities/bindings,
* precomputed transport-MFP grids used by a runtime multiple-scattering model.

---

## Strict final-use assessment

The current non-Møller tables should **not** be used for final RREA photon-feedback evidence. The minimum defensible upgrade is:

1. Direct ESTAR/XCOM source ingestion with source anchors.
2. Brems MFP/CDF/stopping consistency.
3. Runtime Compton final-state sampler.
4. Pair nuclear/triplet split plus correlated final-state sampling.
5. Photoelectric shell/subshell model.
6. e± multiple scattering from a recognized transport model.
7. Positron-specific stopping and annihilation.
8. Manifest and validator changes that make proxy tables impossible to pass as final physics.

[1]: https://physics.nist.gov/PhysRefData/Xcom/Text/intro.html "https://physics.nist.gov/PhysRefData/Xcom/Text/intro.html"
[2]: https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html "https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html"
[3]: https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/index.html?utm_source=chatgpt.com "Electron and Positron Incident"
[4]: https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/bremsstrahlung/ebrem.html "https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/bremsstrahlung/ebrem.html"
[5]: https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/gamma_incident/compton/index.html "https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/gamma_incident/compton/index.html"
[6]: https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/gamma_incident/photoelectric/livermore_photoelectric.html?utm_source=chatgpt.com "Livermore Model — Physics Reference Manual 11.2 ... - Geant4"
[7]: https://physics.nist.gov/PhysRefData/Xcom/Text/chap3.html "https://physics.nist.gov/PhysRefData/Xcom/Text/chap3.html"
[8]: https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/elastic_scattering/msc.html "https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/elastic_scattering/msc.html"
[9]: https://ccwww.kek.jp/pdg/2011/AtomicNuclearProperties/HTML_PAGES/104.html?utm_source=chatgpt.com "Untitled"

There is **not** a trustworthy “final data, use as-is” folder for all non-Møller physics in the attached bundle.

The closest existing folder is:

```text
files/gourbin_rrea_mc_pic_v3_moller_corrected_table_set/
```

but that is **not final for non-Møller**. It contains corrected hard-Møller tables plus many proxy non-Møller tables.

I made you a downloadable handoff package instead:

[Download `gourbin_non_moller_v4_handoff.zip`](sandbox:/mnt/data/gourbin_non_moller_v4_handoff.zip)

It contains:

```text
source_data/
  checked-in ESTAR, XCOM, Seltzer-Berger/BREMX source CSVs

scripts/
  generate_v4_source_anchored_tables.py

generated_tables/
  electron_collision_loss_air.csv
  electron_radiative_loss_air.csv
  electron_total_stopping_anchor_air.csv
  photon_interaction_mfp_air.csv
  photon_channel_probabilities_air.csv
  bremsstrahlung_mfp_air.csv
  brems_photon_energy_cdf_air.csv
  manifest.v4_source_anchored_seed.json
```

Run it offline with:

```bash
cd gourbin_non_moller_v4_handoff
python scripts/generate_v4_source_anchored_tables.py
```

Important caveat: this is a **v4 source-anchored seed**, not a complete final production set. It generates the parts that can be defensibly generated from the checked-in sources:

* ESTAR electron stopping anchors
* XCOM photon rate/channel tables
* Seltzer-Berger brems MFP and photon-energy CDF with rate-yield consistency

It does **not** generate final Compton, pair, photoelectric, positron, elastic, or multiple-scattering tables. Those still need runtime samplers or additional source-derived differential data before final RREA evidence use.


I updated the package here:

[Download `gourbin_non_moller_v4_final_candidate.zip`](sandbox:/mnt/data/gourbin_non_moller_v4_final_candidate.zip)

I did **not** falsely label every non-Møller process as final. The package is now a **strict final-candidate physics handoff**: source-backed pieces are generated, unsafe proxy CDFs are removed, and processes that still need differential runtime sampling or missing source data are marked fail-closed.

What changed:

```text
gourbin_non_moller_v4_final_candidate/
  README.md
  SHA256SUMS.txt

  source_data/
    nist_estar_air.csv
    nist_xcom_air.csv
    seltzer_berger_bremx_air_mixture.csv
    seltzer_berger_bremx_air_components.csv
    ...

  scripts/
    generate_v4_final_candidate_tables.py
    validate_v4_final_candidate_tables.py
    runtime_reference_samplers.py

  generated_tables/
    electron_collision_loss_air.csv
    electron_radiative_loss_air.csv
    electron_total_effective_drag_air.csv
    electron_ion_pair_mfp_air.csv
    photon_interaction_mfp_air.csv
    photon_channel_probabilities_air.csv
    bremsstrahlung_mfp_air.csv
    brems_photon_energy_cdf_air.csv
    brems_photon_angle_model_air.csv
    compton_final_state_model_air.csv
    pair_final_state_model_air.csv
    photoelectric_secondary_model_air.csv
    positron_annihilation_mfp_air.csv
    electron_multiple_scattering_model_air.csv
    positron_multiple_scattering_model_air.csv
    process_status.csv
    manifest.v4_strict_final_candidate.json

  validation/
    validation_report.v4_strict_final_candidate.json

  docs/
    FINAL_PHYSICS_STATUS.md
    RUNTIME_SAMPLER_CONTRACT.md
```

Run it offline with:

```bash
cd gourbin_non_moller_v4_final_candidate
python scripts/generate_v4_final_candidate_tables.py
python scripts/validate_v4_final_candidate_tables.py
```

If you have the corrected hard-Møller explicit energy-loss table, regenerate restricted drag like this:

```bash
python scripts/generate_v4_final_candidate_tables.py \
  --hard-moller-loss-table /path/to/corrected_hard_moller_energy_loss_air.csv

python scripts/validate_v4_final_candidate_tables.py
```

Key strict choices I made:

| Area                                               | Status in updated package                                                              |
| -------------------------------------------------- | -------------------------------------------------------------------------------------- |
| ESTAR electron collision/radiative stopping        | Source-anchored final-candidate table                                                  |
| XCOM photon rates/channel probabilities            | Source-anchored final-candidate table                                                  |
| Seltzer–Berger/BREMX brems MFP + photon-energy CDF | Source-anchored final-candidate table with rate-yield consistency                      |
| Brems angle                                        | Runtime sampler contract, not proxy CDF                                                |
| Compton final state                                | Runtime Klein–Nishina reference sampler, not independent recoil/angle CDFs             |
| Pair final state                                   | Fail-closed until correlated Bethe–Heitler/PENELOPE/Geant4-style sampler is integrated |
| Photoelectric secondaries                          | Fail-closed until shell/subshell source data are added                                 |
| Positron annihilation                              | Added final-candidate MFP plus runtime at-rest two-gamma sampler                       |
| Positron collision/drag                            | Fail-closed; no scaled-electron proxy accepted                                         |
| Elastic/multiple scattering                        | Highland sanity contract only; not marked final low-energy transport                   |

The old unsafe files are intentionally **absent** and the validator fails if they reappear:

```text
compton_recoil_energy_cdf_air.csv
compton_scatter_angle_cdf_air.csv
pair_energy_share_cdf_air.csv
pair_angle_cdf_air.csv
photoelectric_electron_energy_air.csv
electron_elastic_transport_mfp_air.csv
positron_elastic_transport_mfp_air.csv
```

Validation currently passes with:

```text
brems_rate_yield_max_relative_error ≈ 5.6e-13
photon_channel_probability_max_abs_error ≈ 8.7e-14
old proxy files absent = true
runtime sampler smoke tests = pass
```

Important limitation: the checked-in direct ESTAR extract in this package only spans **10 keV to 1 GeV**, while the BREMX source spans **1 keV to 10 GeV** and XCOM spans **1 keV to 100 GeV**. I therefore did not extrapolate ESTAR electron stopping to 10 GeV. ESTAR itself supports electron stopping/range tables over 0.001–10000 MeV, so the right fix is to add a direct extended ESTAR extract rather than reintroduce a smooth proxy. ([NIST][1])

The photon rates remain XCOM-based because XCOM explicitly provides coherent, incoherent, photoelectric, nuclear-pair, and electron-field pair components for compounds/mixtures, with special handling around absorption edges and pair thresholds. ([NIST][2])

For bremsstrahlung, the package now follows the Geant4/Seltzer–Berger logic: discrete photons above threshold and continuous soft loss below threshold must come from the same integrated source, which is why the validator enforces `mean_photon_energy / mfp == discrete_radiative_loss`. ([Geant4][3])

The Compton final state is deliberately a runtime sampler contract because Geant4’s Compton model separates cross section, photon-energy sampling, and final-state kinematics; storing recoil energy and scatter angle as independent CDFs is the wrong schema for final physics. ([Geant4][4])

[1]: https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html "physics.nist.gov"
[2]: https://physics.nist.gov/PhysRefData/Xcom/Text/intro.html "NIST XCOM: Photon Cross Sections Database - Introduction"
[3]: https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/bremsstrahlung/ebrem.html "Seltzer-Berger bremsstrahlung model — Physics Reference Manual  11.4
 documentation"
[4]: https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/gamma_incident/compton/index.html "Compton scattering — Physics Reference Manual  11.2
 documentation"
