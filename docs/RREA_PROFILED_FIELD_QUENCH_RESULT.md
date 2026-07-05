# Profiled-Field Quench Search Result

Status: latest profiled-field local quench diagnostic completed on OLIVIA.

This document records the second profiled-atmosphere objective: with the
profiled `E0` baseline fixed, increase the initially injected electron
population until local field reduction appears.  The preferred local metric is:

```text
cloud_abs_e_fraction_initial_local
```

It compares the current local cloud field to the initial local cloud field in
the injected avalanche channel.  This is the correct metric for the profiled
run because the injected channel is not at a constant-field `0 <= z <= 400 m`
region; it is inside the altitude-dependent above-threshold band.

## Current Setup

The current profiled setup is:

```text
simulation source commit: e64787e
domain altitude range: 9..16 km
domain z range: 0..7000 m
E0_peak: 81 kV/m
injection altitude: 12016.396321365988 m
injection z: 3016.3963213659881 m
active above-threshold altitude band: 11966.396321365988..12343.890326244116 m
active above-threshold z band: 2966.396321365988..3343.8903262441163 m
seed macro-particles: 10000
injected real electrons: 6.042963902381328e16
macro-particle weight: 6.042963902381328e12 real electrons per macro
```

The field profile is zero above the supplied profile altitude range.  The
larger 16 km domain is therefore extra transport space above the active field,
not an extension of the electric field.

## First 10 Percent Local Reduction

The bracketed quench threshold was found in the earlier high-weight profiled
search:

```text
OLIVIA job: 1374310
output path: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_quench_81kv_high_weight_1374310/
lower non-crossing injected electrons: 5.623413251903491e16
lower local field fraction: 0.902558731081583
upper crossing injected electrons: 6.042963902381328e16
first crossing time: 0.975 us
local field fraction at crossing: 0.8998928429647948
```

At the first 10 percent local field-reduction crossing:

```text
weighted kinetic electrons with E >= 1 MeV: 3.2994582906999568e16
weighted kinetic electrons total: 3.882604307279924e16
low-energy AMReX mesh electrons: 2.5631000190960586e21
positive ions: 3.695318470368705e21
negative ions: 1.1322400548685961e21
max conductivity: 8.8264612724087566e-05 S/m
minimum Maxwell relaxation time: 1.0031412974617491e-07 s
```

This answers the local-threshold question for the current profiled model:
about `6.0e16` initially injected real electrons, represented by `10000`
weighted seed macro-particles, were needed to reach the first 10 percent local
field reduction.

## 16 km, 10 us Extension

The latest longer run used the same `E0`, injection point, and seed weight, but
extended the vertical domain to 16 km and ran to 10 us:

```text
OLIVIA build-smoke job: 1374336
OLIVIA 10 us run job: 1374341
job status: COMPLETED, exit code 0:0
run output path: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_quench_81kv_16km_10us_1374341/
max_step: 4000
stop_time: 1.0e-5 s
elapsed wall time: 00:01:28
reported MaxRSS: 2076192K
Slurm epilogue memory usage: about 7.2 GiB
```

The expected altitude reachable by an electron moving upward at `0.9 c` for
10 us from the injection point is about `14714.53 m`, so this run had enough
vertical space for the active transport time without hitting the 16 km top
boundary.

Local field reduction continued slowly after the first crossing:

| time | `cloud_abs_e_fraction_initial_local` | interpretation |
| ---: | ---: | --- |
| 1.0 us | 0.9007087451384594 | about 9.9 percent local reduction |
| 2.0 us | 0.8835192633145813 | about 11.6 percent local reduction |
| 5.0 us | 0.8783627441751128 | about 12.2 percent local reduction |
| 10.0 us | 0.8739740833532628 | about 12.6 percent local reduction |

At 10 us:

```text
cloud_abs_e_fraction_initial_local: 0.87397408335326277
cloud_abs_e_fraction: 0.8515598549879636
cloud_abs_e_v_per_m: 68976.348254025055
cloud_initial_abs_e_v_per_m: 78922.64721326367
profile_active_abs_e_over_initial_mean_r42m: 0.85182886357024334
profile_active_abs_e_over_initial_sigma_weighted_r42m: 0.76161757788504658
profile_active_abs_e_over_initial_ne_low_weighted_r42m: 0.79742382676500867
profile_injection_abs_e_over_initial_mean_r42m: 0.89250757675592429
```

The late-time particle and mesh-fluid populations were:

```text
weighted kinetic electrons with E >= 1 MeV: 0
weighted kinetic electrons total: 0
low-energy AMReX mesh electrons: 1.2219198346188192e16
positive ions: 1.3946656991559733e22
negative ions: 1.3946705202000268e22
max conductivity: 1.8980334371409168e-06 S/m
minimum Maxwell relaxation time: 4.6649272028302179e-06 s
```

Transport and field-solver counters confirm that the C++ WarpX/AMReX path was
active:

```text
kinetic secondary electron count: 44495
photon created count: 1402
photon interaction count: 4221
hard Moller event count: 40695
poisson_replaced_count: 4001
cloud_current_closure_count: 4001
```

The 10 us run did not show full collapse.  It showed a modest additional local
field reduction after the 10 percent crossing, while the energetic electron
population escaped or thermalized by late time and the remaining channel was
mostly low-energy mesh electrons plus positive and negative ion densities.

## 16 km, 100 us Ion/Field Relaxation Extension

A follow-up run kept the same profiled-field setup, injection point, injected
weight, grid, and cloud-current closure, but increased the simulated time to
100 us:

```text
OLIVIA job: 1374348
run output path: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_quench_81kv_16km_100us_8mpi_1374348/
status: COMPLETED, exit code 0:0
stop_time: 1.0e-4 s
max_step: 40000
MPI ranks: 8
CPUs per rank: 2
requested memory: 40G
WarpX step elapsed time: 00:06:36
WarpX step MaxRSS: 6479656K
batch elapsed time including copy-back: 00:14:59
```

Only compact processed outputs are retained for this run:

```text
profiled_quench_100us_summary.json
m_6.04296390e12/rrea_reduced.csv
m_6.04296390e12/command.json
m_6.04296390e12/profiled_quench_seed_schedule.csv
small stdout/stderr/status files
```

The full per-step `rrea_diag` mesh directory was deleted after extracting the
summary because it created about `240000` filesystem entries.  After cleanup,
the retained run directory is about `27 MB`, and OLIVIA `dusage` reported the
project at about `79.4 GiB / 1 TiB` and `678311 / 1000000` files.

The 100 us field and carrier checkpoints were:

| time | `cloud_abs_e_fraction_initial_local` | low-energy electrons | positive ions | negative ions |
| ---: | ---: | ---: | ---: | ---: |
| 1 us | 0.9022483821661493 | 3.028242920295908e21 | 4.4022466086326507e21 | 1.374030071917138e21 |
| 2 us | 0.8854701039256078 | 4.141710706590491e21 | 1.5178826270495704e22 | 1.103717410209654e22 |
| 5 us | 0.880415761934487 | 1.1122599313927641e19 | 1.5255782300484045e22 | 1.524472012476612e22 |
| 10 us | 0.8760959973025614 | 1.1412576868721668e16 | 1.5256750447439181e22 | 1.5256799464501233e22 |
| 20 us | 0.8675319228858088 | 2.6898524119780526e9 | 1.5256766744627786e22 | 1.5256827174263993e22 |
| 50 us | 0.8423387318443041 | 2.3553721595553035e-17 | 1.5256766744627786e22 | 1.5256827174266681e22 |
| 100 us | 0.801965367358093 | 8.762163385351103e-61 | 1.5256766744627786e22 | 1.5256827174266681e22 |

At 100 us:

```text
cloud_abs_e_fraction_initial_local: 0.801965367358093
cloud_abs_e_fraction: 0.781397899128801
profile_active_abs_e_over_initial_mean_r42m: 0.7861208666366521
profile_active_abs_e_over_initial_sigma_weighted_r42m: 0.6874162134331518
profile_active_abs_e_over_initial_ne_low_weighted_r42m: 0.7172743995752066
profile_injection_abs_e_over_initial_mean_r42m: 0.8169335368746985
weighted kinetic electrons with E >= 1 MeV: 0
weighted kinetic electrons total: 0
low-energy AMReX mesh electrons: 8.762163385351103e-61
positive ions: 1.5256766744627786e22
negative ions: 1.5256827174266681e22
max conductivity: 1.9831912736112655e-06 S/m
minimum Maxwell relaxation time: 4.464616162150152e-06 s
poisson_replaced_count: 40001
cloud_current_closure_count: 40001
```

This longer run is best interpreted as post-avalanche field/fluid relaxation.
The energetic electrons are gone by late time, the free low-energy electrons
have attached away, and the remaining charge carriers are mostly nearly
balanced positive and negative ion mesh densities.  The local field continues to
decline from about 12.4 percent reduction at 10 us to about 19.8 percent
reduction at 100 us in the cloud-current metric.  The ion densities do not
physically drift far over this time; the continued change is the model's
field/charge relaxation under the retained mesh-fluid ion channel and cloud
closure.

## Native Ion-Drift Upgrade

After the 100 us evidence above, the preferred long-time implementation was
upgraded so positive and negative ion drift is handled directly inside the
C++/AMReX low-energy fluid update. The old Python post-avalanche fluid
continuation remains available only as a debug/comparison tool.

The native path now supports:

```text
rrea.ion_drift_enable = 1
rrea.ion_mobility_model = reduced_stp_density_scaled
rrea.positive_ion_reduced_mobility_stp_m2_per_vs = 1.4e-4
rrea.negative_ion_reduced_mobility_stp_m2_per_vs = 1.9e-4
rrea.ion_mobility_density_ratio_floor = 0.05
rrea.ion_drift_cfl = 0.5
```

With this mode enabled, a single native WarpX/AMReX run can continue to
`100 us` with the mesh low-energy electrons, positive ions, negative ions,
conductivity, charge density, and field feedback all evolving in the same
state. Compact video diagnostics read native fields directly at every frame;
no video-derived ion handoff is needed.

## Rerun

On OLIVIA, after copying committed source with `git archive HEAD`, running
`cost`, and checking `dusage`, submit the profiled quench workflow through
Slurm:

```bash
cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest
sbatch --parsable cluster/olivia/slurm_rrea_profiled_quench_search.sbatch
```

To force a specific calibrated peak field:

```bash
PROFILED_E0_PEAK_KV_PER_M=81 \
sbatch --parsable cluster/olivia/slurm_rrea_profiled_quench_search.sbatch
```

Expected output:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_quench_search_<JOBID>/
profiled_quench_search_summary.json
```
