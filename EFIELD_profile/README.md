# Profiled Atmosphere Inputs

This directory contains the small checked-in inputs for the profiled-atmosphere
RREA calibration and quench workflow.

The simulation coordinate is:

```text
altitude_m = 9000 + z_m
z = 0 m      -> 9 km MSL
z = 5000 m   -> 14 km MSL
```

Required CSV files:

- `digitized_efield_profile.csv`: electric-field shape versus altitude.  The
  run scripts normalize this profile by its peak absolute value and scale it by
  one free parameter, `E0_peak`.
- `rrea_threshold_NRLMSISE00_gulf_284kVpm.csv`: altitude-dependent neutral
  density ratio and RREA threshold used for transport scaling and automatic
  injection-altitude selection.

The PNG files in this directory are visual references only; the profiled run
path uses the CSV files.
