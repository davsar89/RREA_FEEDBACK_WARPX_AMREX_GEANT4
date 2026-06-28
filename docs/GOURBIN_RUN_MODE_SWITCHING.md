# Gourbin Run Mode Switching

This note keeps the two main run modes separate and easy to rerun.

## Constant Field And Constant Density

Use this mode to sanity-check avalanche multiplication in the simple reference
setup.  It uses a uniform vertical acceleration field over the lower field
region and a scalar air-density ratio.

Key settings:

```text
gourbin.initial_field_mode = constant
gourbin.air_density_model = constant_altitude
gourbin.transport_density_ratio = 0.25
interaction manifest = gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json
field region = 0 <= z <= 400 m
seed energy = 1 MeV by default
```

OLIVIA launcher:

```bash
CONSTANT_INTERACTION_MANIFEST=gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json \
CONSTANT_E0_VALUES_KVPM="150 175 200 225" \
CONSTANT_DENSITY_RATIO=0.25 \
CONSTANT_MACRO_COUNT=10000 \
CONSTANT_INJECTED_REAL_ELECTRONS=10000 \
sbatch cluster/olivia/slurm_gourbin_constant_field_density_check.sbatch
```

Compact results are staged under:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/constant_field_density_check_<JOBID>/
```

The most useful output file is:

```text
constant_field_density_check_runs.csv
```

## Altitude-Profiled Field And Density

Use this mode for the realistic 9-14 km atmosphere experiment.  It maps
simulation coordinate `z = 0..5000 m` to altitude `9..14 km` and scales the
digitized electric-field profile by one free peak value `E0`.

Key settings:

```text
gourbin.initial_field_mode = altitude_profile
gourbin.air_density_model = altitude_profile
interaction manifest = gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json
field profile = EFIELD_profile/digitized_efield_profile.csv
density/threshold profile = EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
altitude_m = 9000 + z_m
```

OLIVIA launcher:

```bash
PROFILED_INTERACTION_MANIFEST=gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json \
PROFILED_E0_VALUES="115 125" \
PROFILED_E0_SEED_ENERGY_EV_VALUES="1.0e6 1.0e7" \
PROFILED_E0_MACRO_COUNT=10000 \
PROFILED_E0_INJECTED_REAL_ELECTRONS=10000 \
sbatch cluster/olivia/slurm_gourbin_profiled_e0_six_lambda_search.sbatch
```

Compact results are staged under:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_e0_six_lambda_search_<JOBID>/
```

The most useful output file is:

```text
profiled_e0_search_runs.csv
```

## OLIVIA Checklist

Before either mode:

```text
1. Read the OLIVIA connection/workflow docs.
2. Copy committed source with git archive HEAD.
3. Run cost.
4. Run dusage.
5. Submit only Slurm jobs.
```

Use constant mode for controlled multiplication checks.  Use profiled mode for
altitude-dependent field/density physics and injection at the bottom of the
above-threshold electric-field region.

The older v3 photon-feedback table set remains available for baseline
comparison at:

```text
gourbin_rrea_mc_pic_v3_photon_feedback_table_set/manifest.rrea_mc_pic_v3_photon_feedback.json
```

The corrected hard-Moller path uses the same WarpX/AMReX code but a reviewed
integrated Moller delta-electron production table with a 100 keV hard-secondary
threshold.
