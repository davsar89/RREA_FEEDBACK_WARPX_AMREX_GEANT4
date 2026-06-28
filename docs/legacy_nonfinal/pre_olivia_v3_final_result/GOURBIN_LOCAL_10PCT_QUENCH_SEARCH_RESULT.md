# Gourbin Local 10% Field-Reduction Search Result

Local 10% field-reduction search status: passed.

Date: 2026-06-24 CEST.

## Scope

This evidence records a targeted OLIVIA search for the first named local metric
crossing `E/E0 <= 0.9` with the validated cloud-current closure enabled. It is
not a new nine-case production array. The run keeps the v3 photon-feedback
transport result separate from the corrected local-discharge threshold search.

The reported metric is `cloud_abs_e_fraction` for the active channel
`r <= 42 m`, `0 <= z <= 400 m`.

## Provenance

- Sweep workflow source commit: `9bc8b93`.
- C++ physics executable: existing source-built WarpX/AMReX RZ executable from
  the validated local-quench source line; the sweep commit added Python/Slurm
  workflow only.
- Remote root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke`.
- Remote source marker:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest/CODEX_SOURCE_COMMIT`.
- Sweep script: `scripts/run_gourbin_10pct_local_quench_search.py`.
- Slurm wrapper: `cluster/olivia/slurm_gourbin_10pct_local_quench_search.sbatch`.

## Quota Snapshots

`cost` was run before each Slurm submission.

- Before initial sweep, available billing hours: `37912.99`.
- Before sub-1x refinement, available billing hours: `37931.85`.
- GPU usage/request: `0.00`.

Snapshots were saved under:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_cost_snapshot_10pct_9bc8b93.txt
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_cost_snapshot_10pct_refine_9bc8b93.txt
```

## Slurm Jobs

Initial sweep:

- Job ID: `1371255`.
- `sacct`: `1371255|gourbin_10pct_quench|COMPLETED|00:01:10||48G|8|1|0:0`.
- Batch peak RSS: `275872K`.
- Consumed billing hours: `0.3`.
- Output:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371255`.

Sub-1x rate refinement:

- Job ID: `1371266`.
- `sacct`: `1371266|gourbin_10pct_quench|COMPLETED|00:03:45||48G|8|1|0:0`.
- Batch peak RSS: `171240K`.
- Largest WarpX subrun RSS in `sacct`: `583616K`.
- Consumed billing hours: `1.0`.
- Output:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371266`.

## Controlled Local Closure Threshold

The controlled density search prescribed uniform `ne_low` inside
`r <= 42 m`, `0 <= z <= 400 m`, with `dt = 2.5 ns` and `20` steps
(`50 ns`). The tighter bisection from job `1371255` bracketed the threshold:

| Bound | `ne_low` `m^-3` | Total low-energy electrons | `cloud_abs_e_fraction` |
| --- | ---: | ---: | ---: |
| Lower, non-crossing | `1.1116912579106318e15` | `2.4642946563363334e21` | `0.9000136438068197` |
| Upper, crossing | `1.1131301993804792e15` | `2.46748436908229e21` | `0.8998912375454262` |

At the crossing upper bound:

- First crossing time: `5.000000000000002e-08 s`.
- `sigma = 1.783431196047165e-05 S/m`.
- `tau_M = 4.964692684766652e-07 s`.
- `ohmic_current_proxy_A_0_400m_r42m = -35293.464734329405 A`.
- Predicted `d|E|/dt` for `r <= 42 m`:
  `-725032782235.72327 V m^-1 s^-1`.
- Measured `d|E|/dt` for `r <= 42 m`:
  `-725032782235.69434 V m^-1 s^-1`.

Interpretation: a 10% local field reduction over `50 ns` requires about
`2.47e21` low-energy electrons in the active `42 m` radius, `400 m` high
channel under this closure.

## v3 Strongest-Rate Multiplier Search

The v3 strongest paper-rate schedule was scaled by macro-particle weight while
keeping the same native WarpX/AMReX transport path, photon feedback, split
low-energy mesh sources, and cloud-current closure.

The first pass showed that `1x` already crossed:

- Effective injection rate: `2.94e21 s^-1`.
- First crossing time: `8.249999999999946e-07 s`.
- `cloud_abs_e_fraction = 0.8988827415734856`.

The sub-1x refinement from job `1371266` bracketed the multiplier threshold:

| Bound | Multiplier of `2.94e21 s^-1` | Effective rate `s^-1` | `cloud_abs_e_fraction` |
| --- | ---: | ---: | ---: |
| Lower, non-crossing | `0.14081520232603023` | `4.139966948385289e20` | `0.9006561317859016` |
| Upper, crossing | `0.14234857934458645` | `4.1850482327308416e20` | `0.8996331349369977` |

At the crossing upper bound:

- First crossing time: `1.6499999999999867e-06 s`.
- Schedule total injected physical electrons: `6.989030548661496e14`.
- Instantaneous real-electron count: `2.0669374445266633e20`.
- Low-energy real-electron count: `2.0669289640369956e20`.
- Kinetic real-electron count: `8.4804896677446388e14`.
- Photon real count: `8.3868366583926074e11`.
- Positron real count: `1.6983344233245025e13`.
- `max_ne_low = 1.3465512063140991e14 m^-3`.
- `max_sigma = 2.1699701332002855e-06 S/m`.
- `min_tau_M = 4.0803270410647488e-06 s`.
- `ohmic_current_proxy_A_0_400m_r42m = -2577.2374669153446 A`.
- Predicted `d|E|/dt` for `r <= 42 m`:
  `-57907638037.143913 V m^-1 s^-1`.
- Measured `d|E|/dt` for `r <= 42 m`:
  `-57668536688.560242 V m^-1 s^-1`.
- `transport_ionization_weight = 4.6643911652208869e20`.
- `photon_seeded_electron_weight = 4.8133453388628606e14`.
- `cloud_current_closure_count = 661`.
- `poisson_replaced_count = 661`.

Interpretation: in the corrected v3 local-discharge path, 10% local channel
field reduction is bracketed at about `0.141-0.142x` of the strongest paper
rate, or roughly `4.14e20-4.19e20 s^-1`, by the end of the `1.67 us` run.

## Artifact Paths

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371255/local_10pct_quench_search_summary.json
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371255/uniform_density_search_runs.csv
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371266/local_10pct_quench_search_summary.json
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371266/rate_multiplier_search_runs.csv
```
