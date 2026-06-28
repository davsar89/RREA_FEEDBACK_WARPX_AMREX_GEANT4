# Profiled-Field E0 Calibration Result

Status: current profiled-atmosphere calibration baseline recorded.

This document records the calibrated profiled-atmosphere setup used for the
latest quench diagnostics.  The simulation coordinate maps to altitude as:

```text
altitude_m = 9000 + z_m
z = 0..7000 m -> 9..16 km mean-sea-level altitude
```

The electric-field shape comes from:

```text
EFIELD_profile/digitized_efield_profile.csv
```

The density ratio and RREA threshold come from:

```text
EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
```

The profiled field is scaled by one free parameter, the peak field `E0`.  The
field profile itself is only defined over the digitized altitude range ending
near `14.062858 km`; in the 16 km-domain runs the initialized field is set to
zero above that profile range rather than being clamped to the last sampled
value.  This keeps extra upper-domain space available for escaping particles
without inventing electric field above the supplied profile.

## Current Calibration Baseline

The corrected hard-Moller profiled scan selected this working baseline for the
quench search:

```text
E0_peak = 81 kV/m
injection altitude = 12016.396321365988 m
injection z = 3016.3963213659881 m
active above-threshold altitude band = 11966.396321365988..12343.890326244116 m
active above-threshold z band = 2966.396321365988..3343.8903262441163 m
```

This baseline is the one used by the latest 10 us, 16 km-domain quench
diagnostic.  The practical calibration target remains the peak in-domain
weighted native electron multiplication for `E >= 1 MeV`, approximately:

```text
M_1MeV ~= exp(6) = 403
accepted diagnostic window: 250 <= M_1MeV <= 700
```

The `81 kV/m` baseline was retained because it was the useful bracket point in
the corrected profiled scan: nearby lower fields were too weak, while slightly
higher fields became much hotter.  Constant-field and constant-density
diagnostics remain separate workflows; this file describes only the
altitude-profiled field and density path.

## Latest OLIVIA Evidence

The latest source/build evidence for the 16 km profiled path is:

```text
simulation source commit: e64787e
OLIVIA build-smoke job: 1374336
build status: COMPLETED, exit code 0:0
installed executable: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz
```

Quota and disk snapshots were saved on OLIVIA at:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_cost_profiled_10us_e64787e.txt
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_dusage_profiled_10us_e64787e.txt
```

At the time of this run, `cost` showed about `30775.82` available billing
hours.  `dusage` showed the project area using about `79.3 GiB` of `1 TiB` and
`677758` of `1000000` files.

## Rerun

On OLIVIA, copy committed source with `git archive HEAD`, run `cost`, check
`dusage`, and submit the profiled calibration workflow through Slurm:

```bash
cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest
sbatch --parsable cluster/olivia/slurm_gourbin_profiled_e0_six_lambda_search.sbatch
```

Expected output:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_e0_six_lambda_search_<JOBID>/
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_e0_six_lambda_search_latest -> same directory
```

The main summary file is:

```text
profiled_e0_six_lambda_search_summary.json
```
