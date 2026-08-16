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
- `rrea_threshold_NRLMSISE00_gulf_284kVpm.csv`: the absolute neutral
  mass-density profile versus altitude. The density ratio and the scaled RREA
  threshold are DERIVED from it against explicit reference densities -- the
  file's own `*_ratio_to_sea_level` and `RREA_Eth_abs_kV_per_m` columns are
  deliberately not read (see `scripts/rrea_profiled_atmosphere.py`).
