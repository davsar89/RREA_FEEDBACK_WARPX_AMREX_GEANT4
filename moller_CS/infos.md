## Recommendation

Replace the ad hoc table with the **integrated Møller delta-electron production cross section** used in standard electron-photon transport codes. For an incident electron of kinetic energy (K), count a “hard” secondary only when the lower-energy outgoing electron has kinetic energy

[
T_\mathrm{sec}\ge T_\mathrm{cut}.
]

Because the two outgoing electrons are indistinguishable, the secondary-energy integration runs from (T_\mathrm{cut}) to (K/2); therefore no event is possible for (K\le 2T_\mathrm{cut}). This is the same convention described in EGSnrc and Geant4 for explicit Møller/delta-ray production. Geant4 also states that above the production threshold ionization loss is simulated by explicit delta rays, while below it the loss remains continuous. ([nrc-cnrc.github.io][1])

For primary kinetic energy (K), define

[
\tau=\frac{K}{m_ec^2},\qquad \gamma=1+\tau,\qquad
\beta^2=1-\gamma^{-2},\qquad x=\frac{T_\mathrm{cut}}{K}.
]

For (0<x<1/2), the integrated cross section **per target electron** is

[
\sigma_e(K,T_\mathrm{cut}) =
\frac{2\pi r_e^2}{\beta^2\tau}
\left[
\frac{\tau^2}{\gamma^2}\left(\frac12-x\right)
+\frac1x-\frac1{1-x}
-\frac{2\gamma-1}{\gamma^2}
\ln\left(\frac{1-x}{x}\right)
\right].
]

Then the dry-air mean free path is

[
\lambda(K,T_\mathrm{cut}) =
\frac{1}{n_e,\sigma_e(K,T_\mathrm{cut})}.
]

For dry air I used NIST STAR “Air, Dry (near sea level)” density (1.20479\times10^{-3},\mathrm{g,cm^{-3}}), mean excitation energy (I=85.7,\mathrm{eV}), and the NIST C/N/O/Ar mass fractions. This gives

[
n_e = 3.62185\times 10^{26}\ \mathrm{electrons,m^{-3}}.
]

For a simulation density ratio (r=\rho/\rho_0),

[
\lambda(r)=\lambda_\mathrm{STP}/r.
]

NIST ESTAR uses Bethe collision stopping theory with Sternheimer density-effect corrections for stopping powers; those corrections belong in the continuous/restricted stopping power, not in the discrete free-electron Møller production cross section above a specified hard cutoff. ([NIST][2])

## Numerical scale of the corrected table

These are STP mean free paths from the formula above. At density ratio 0.25, multiply by 4.

| Primary kinetic energy | (T_\mathrm{cut}=1) keV |  10 keV |     100 keV |       1 MeV |
| ---------------------: | ---------------------: | ------: | ----------: | ----------: |
|                0.1 MeV |               0.0344 m | 0.481 m | not allowed | not allowed |
|                  1 MeV |               0.0964 m | 0.993 m |     12.25 m | not allowed |
|                7.3 MeV |               0.1079 m | 1.080 m |     10.95 m |     126.4 m |
|                 10 MeV |               0.1081 m | 1.082 m |     10.91 m |     119.5 m |
|                100 MeV |               0.1083 m | 1.083 m |     10.84 m |     108.9 m |

At density ratio 0.25 and near the typical RREA mean energy of about 7.3 MeV, the corresponding mean free paths are approximately:

| Threshold | MFP at 0.25 STP |
| --------: | --------------: |
|     1 keV |         0.431 m |
|    10 keV |          4.32 m |
|   100 keV |          43.8 m |
|     1 MeV |           506 m |

So a table giving hundreds of km near MeV energies is not a physical Møller knock-on production table for any of these thresholds. It is low by factors ranging from thousands to millions, depending on the intended secondary threshold.

## Which threshold to use

Use **1 keV** only if the code really transports keV electrons with realistic elastic scattering, inelastic loss, attachment/thermalization, and then deposits them when they fall below the fluid cutoff. This is a transport production cut, not a “runaway-capable” cut. It will produce many kinetic particles, most of which should not become runaway electrons.

Use **10 keV** if you want fewer explicit particles but still want to resolve a substantial part of the knock-on spectrum. In near-threshold RREA fields, many 10 keV electrons will still not run away.

Use **100 keV** as the most defensible reduced RREA source cutoff if the code cannot faithfully model sub-100-keV electron transport. At your example density ratio 0.25 and fields 150–225 kV/m, the reduced sea-level-equivalent field is 600–900 kV/m. Published Geant4/RREA comparisons cite runaway threshold energies ranging from hundreds of keV at weaker fields to tens of keV at very strong fields, so 100 keV is a physically motivated coarse cutoff, not a tuning knob. ([wwwperso.lpc2e.cnrs.fr][3])

Use **1 MeV** only if you intentionally want to count already-relativistic secondaries. It is usually too conservative for avalanche multiplication because it discards the abundant 100 keV–1 MeV secondaries that can be accelerated into the runaway population.

## RREA validation check

A standard RREA avalanche-length approximation is

[
\ell \simeq \frac{7.3\times10^6\ \mathrm{V}}
{E-E_d},
\qquad
E_d\simeq 2.76\times10^5,r\ \mathrm{V/m},
]

with (r) the air-density ratio. Dwyer/Cummer describe this as a Monte-Carlo-fitted avalanche/attenuation length, with (E_\mathrm{th}\simeq2.84\times10^5 r,\mathrm{V/m}). ([people.ee.duke.edu][4])

For (r=0.25):

|    Field | Estimated avalanche length | Multiplication over 400 m |
| -------: | -------------------------: | ------------------------: |
| 150 kV/m |                      ~90 m |                      ~85× |
| 175 kV/m |                      ~69 m |                     ~330× |
| 200 kV/m |                      ~56 m |                  ~1.3×10³ |
| 225 kV/m |                      ~47 m |                  ~5.2×10³ |

Those are order-of-magnitude expectations for a sufficiently resolved RREA model, not guarantees for a particular finite-domain PIC/fluid coupling. They show that a hard-secondary MFP of ~44 m for (T_\mathrm{cut}=100) keV at 0.25 STP is compatible with avalanche lengths of tens to hundreds of meters. A hundreds-of-km MFP is not compatible with substantial multiplication over a 400 m acceleration region.

## Implementation cautions

Do not double-count ionization energy. If you explicitly create Møller secondaries above (T_\mathrm{cut}), subtract the sampled secondary kinetic energy from the primary and use a **restricted** continuous stopping power below (T_\mathrm{cut}). Geant4’s ionization model explicitly separates delta rays above threshold from continuous soft losses below threshold. ([Geant4][5])

The 1 keV table is formally in the Geant4 production-cut range, but it is close enough to atomic binding energies that a review may ask why a free-electron Møller model is acceptable there. For RREA multiplication, the 10–1000 keV thresholds are much less sensitive to binding corrections. For detailed sub-keV or few-keV electron spectra, compare against PENELOPE/Livermore/EEDL-style models.

## Files

I generated STP CSV tables and a reproducible script. The default file name uses **1 keV**, matching your current “promote above 1 keV” rule. The script can regenerate the default with any threshold.

Package with all files: [moller_air_tables_package.zip](sandbox:/mnt/data/moller_air_tables_package.zip)

Key individual files:

[Default 1 keV table: electron_hard_moller_mfp_air.csv](sandbox:/mnt/data/electron_hard_moller_mfp_air.csv)
[1 keV table](sandbox:/mnt/data/electron_hard_moller_mfp_air_T1keV.csv)
[10 keV table](sandbox:/mnt/data/electron_hard_moller_mfp_air_T10keV.csv)
[100 keV table](sandbox:/mnt/data/electron_hard_moller_mfp_air_T100keV.csv)
[1 MeV table](sandbox:/mnt/data/electron_hard_moller_mfp_air_T1MeV.csv)
[Secondary-energy CDF, default 1 keV](sandbox:/mnt/data/electron_moller_secondary_cdf_air.csv)
[Generator script](sandbox:/mnt/data/generate_moller_air_tables.py)
[Metadata](sandbox:/mnt/data/electron_hard_moller_mfp_air_metadata.txt)

Example commands:

```bash
# Regenerate all four MFP tables at STP
python generate_moller_air_tables.py --output-dir .

# Generate only a 100 keV effective RREA-source table under the default filename
python generate_moller_air_tables.py --output-dir . --threshold-eV 1e5

# Also generate a CDF table for secondary-energy sampling
python generate_moller_air_tables.py --output-dir . --threshold-eV 1e5 --make-cdf
```

The CDF table uses columns:

```text
primary_energy_eV,secondary_energy_eV,cdf
```

For sampling without a table, use

[
F(T)=
1-\frac{B(T/K)}{B(T_\mathrm{cut}/K)},
]

where

[
B(y)=
\frac{\tau^2}{\gamma^2}\left(\frac12-y\right)
+\frac1y-\frac1{1-y}
-\frac{2\gamma-1}{\gamma^2}\ln\left(\frac{1-y}{y}\right).
]

Sample (T_\mathrm{sec}\in[T_\mathrm{cut},K/2]), choose azimuth uniformly, then apply two-body Møller kinematics for the outgoing directions.

[1]: https://nrc-cnrc.github.io/EGSnrc/doc/pirs701-egsnrc.pdf "https://nrc-cnrc.github.io/EGSnrc/doc/pirs701-egsnrc.pdf"
[2]: https://physics.nist.gov/cgi-bin/Star/compos.pl?matno=104&refer=ap "https://physics.nist.gov/cgi-bin/Star/compos.pl?matno=104&refer=ap"
[3]: https://wwwperso.lpc2e.cnrs.fr/~scelesti/Publications_files/Skeltved_JGR_2014.pdf "https://wwwperso.lpc2e.cnrs.fr/~scelesti/Publications_files/Skeltved_JGR_2014.pdf"
[4]: https://people.ee.duke.edu/~cummer/reprints/156_Dwyer13_JGR_TGFModelAndMeasurement.pdf "https://people.ee.duke.edu/~cummer/reprints/156_Dwyer13_JGR_TGFModelAndMeasurement.pdf"
[5]: https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/ionisation/eion.html "https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/ionisation/eion.html"
