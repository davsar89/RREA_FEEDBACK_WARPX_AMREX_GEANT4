# Strict status

Use this package as a reproducible starting point for the v4 upgrade, not as final physics.

## Safe to treat as source-anchored seed data

- ESTAR electron collision/radiative stopping anchors.
- XCOM photon component rates after unit conversion.
- Seltzer-Berger brems photon-energy CDF and MFP/loss generated from the same differential source and cutoff.

## Not safe for final evidence without further work

- Any v3 non-Møller proxy final-state CDFs.
- Current independent Compton recoil-energy and scatter-angle CDFs.
- Current pair energy-share and angle CDFs.
- Current photoelectric single effective binding-energy table.
- Current elastic/multiple-scattering proxy tables.
- Current positron tables without positron-specific stopping and annihilation.

## Minimum next code work

Prefer runtime differential samplers for Compton, pair production, multiple scattering, positron annihilation, and brems angles. Keep pretabulated CSVs for scalar source rates, stopping anchors, shell probabilities, and brems photon-energy CDFs.
