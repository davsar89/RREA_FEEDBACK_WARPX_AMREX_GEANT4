# Gourbin Two-Rate Pilot Result

Two-rate pilot status: passed.

Final array approval status: not approved. Do not submit the nine-case final
array until the user explicitly approves it after reviewing this pilot evidence.

## Scope

- Date: June 23, 2026.
- Source archive copied to OLIVIA from local HEAD: `96fb793`.
- Reviewed source commit inside the bundle: `921f989`.
- OLIVIA remote root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke`.
- WarpX executable: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz`.
- Build-smoke basis: job `1357313`, `COMPLETED`, exit `0:0`.
- Pilot job: `1358216`, `COMPLETED`, exit `0:0`.
- Pilot rates: `2.94e13 s^-1` and `2.94e21 s^-1`.
- Pilot runtime override: `max_step=20`, `stop_time=3.34e-09`, `gourbin.diag_interval=1`.
- V2 manifest SHA256: `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d`.
- Table class: `rrea_per_particle_mc_pic_no_photon_feedback`.
- Photon feedback: disabled.

## Quota Snapshots

`cost` was run before both Slurm submissions.

Before build-smoke:

- Account: `nn9526k`.
- Available billing hours: `46073.80`.
- Running billing hours: `1483.12`.
- Pending billing hours: `5280.00`.

Before two-rate pilot:

- Account: `nn9526k`.
- Available billing hours: `46066.87`.
- Running billing hours: `1473.36`.
- Pending billing hours: `5280.00`.

## Slurm Evidence

Build-smoke:

- Job: `1357313`.
- State: `COMPLETED`.
- Exit code: `0:0`.
- Elapsed: `00:05:30`.
- Output log: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_1357313.out`.
- Smoke dir: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/olivia_amrex_build_smoke_1357313`.

Pilot:

- Job: `1358216`.
- Job name: `gourbin_2rate`.
- State: `COMPLETED`.
- Exit code: `0:0`.
- Elapsed: `00:00:11`.
- Output log: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_2rate_1358216.out`.
- Run root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216`.

Key log lines:

```text
RREA MC/PIC v2 table validation passed: gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json
amrex_final_requirements_passed issues=0
Running pilot rate_2.94e13
Running pilot rate_2.94e21
analyzed 2 cases into /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216/self_field_analysis
Two-rate pilot output: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216
```

## Artifacts

- Summary: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216/two_rate_pilot_summary.json`.
- Self-field JSON: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216/self_field_analysis/self_field_collapse_analysis.json`.
- Self-field CSV: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216/self_field_analysis/self_field_collapse_analysis.csv`.
- Self-field report: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216/self_field_analysis/self_field_collapse_analysis.md`.
- Low-rate reduced diagnostics: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216/rate_2.94e13/gourbin_reduced.csv`.
- High-rate reduced diagnostics: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_two_rate_pilot_1358216/rate_2.94e21/gourbin_reduced.csv`.

## Summary Metrics

| Case | Classification | `N_inst_e_real` | Mean field fraction | P10 field fraction | `poisson_replaced_count` | `max_sigma` |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `rate_2.94e13` | `threshold_not_reached` | `2.5952692671315545e8` | `0.9987188377977044` | `1.0008563917281426` | `3` | `1.5786335513360348e-16` |
| `rate_2.94e21` | `threshold_not_reached` | `2.5952692671315548e16` | `0.9987188941439661` | `1.0008564712457293` | `3` | `1.578633551336035e-08` |

Transport counters were nonzero in both cases:

| Case | Ionization weight | Low-secondary weight | Kinetic-secondary weight | Photon-created weight |
| --- | ---: | ---: | ---: | ---: |
| `rate_2.94e13` | `2.6045692099367243e8` | `2.6045692099367243e8` | `0` | `0` |
| `rate_2.94e21` | `2.6045692099367236e16` | `2.6045692099367236e16` | `0` | `0` |

Both pilot cases are classified `threshold_not_reached`, which is acceptable for
this deliberately short reduced-runtime pilot. The pilot proves source-built
WarpX/AMReX execution, v2 table loading and hash checking, native seed
injection, table-driven electron ionization bookkeeping, split low-energy mesh
source deposition, conductivity diagnostics, and custom Poisson replacement on
OLIVIA.

The high-rate pilot shows a nonzero conductivity response and measurable field
change, but it does not show collapse in this reduced run:

- `max_sigma = 1.578633551336035e-08 S/m`.
- `field_fraction_mean_0_400m = 0.9987188941439661`.
- `field_fraction_min_0_400m = 0.75`.
- `photon_created_weight = 0`, as expected for the v2 no-photon-feedback model.

## Decision

The v2 two-rate pilot gate is passed. The nine-case final array remains blocked
until explicit user approval is given for the production Slurm array.
