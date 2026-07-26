# Profiled Atmosphere Inputs

This directory contains the checked-in atmosphere and electric-field profiles
used by production captures and Coleman-Dwyer comparisons.

The simulation coordinate is:

```text
altitude_m = 9000 + z_m
z = 0 m      -> 9 km MSL
z = 5000 m   -> 14 km MSL
```

Required CSV files:

- `digitized_efield_profile.csv`: electric-field shape versus altitude. The
  capture driver normalizes it by its peak absolute value and applies the
  requested case value, `E0_peak`.
- `rrea_threshold_NRLMSISE00_gulf_284kVpm.csv`: altitude-dependent neutral
  density ratio and RREA threshold used for transport scaling and automatic
  injection-altitude selection.
