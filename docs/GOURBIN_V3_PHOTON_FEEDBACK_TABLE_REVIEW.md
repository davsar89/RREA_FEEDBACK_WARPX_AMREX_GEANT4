# Gourbin v3 Photon-Feedback Table Review

Production table review status: passed for local v3 final-candidate source
packaging.

v3 photon-feedback table review status: passed.

Manifest:

- Path: `gourbin_rrea_mc_pic_v3_photon_feedback_table_set/manifest.rrea_mc_pic_v3_photon_feedback.json`
- SHA256: `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21`
- Schema version: `3`
- Table class: `rrea_per_particle_mc_pic_photon_feedback`
- Photon feedback: `enabled`
- Positron transport: `enabled`
- Extrapolation policy: `forbidden`

Scope:

- Electron collisional loss, ion-pair source, hard Moller secondaries, elastic
  transport, multiple scattering, runaway threshold.
- Electron bremsstrahlung photon creation with photon energy and angle CDFs.
- Photon interaction MFP and channel probabilities for Compton,
  photoelectric, and pair production.
- Compton recoil/scatter CDFs, photoelectric electron energy, pair energy share
  and angle CDFs.
- Positron collisional loss, effective drag, elastic transport, and multiple
  scattering.

Source policy:

The v3 directory commits compact curated dry-air ESTAR/XCOM-style extracts plus
GRRR-style electron-side reference data and generated MC tables. Photon
attenuation now derives from archived NIST XCOM mass attenuation converted from
`cm^2/g` to inverse meters using the archived dry-air density, with one value per
absorption-edge energy for interpolation. OLIVIA builds do not fetch network
data. Rayleigh/coherent scattering is ignored in v3 because it does not directly
create charged feedback.

Limitations:

This table review is necessary but not sufficient for final promotion. The v3
OLIVIA smoke, v3 two-rate pilot, and v3 nine-case final array remain pending.
