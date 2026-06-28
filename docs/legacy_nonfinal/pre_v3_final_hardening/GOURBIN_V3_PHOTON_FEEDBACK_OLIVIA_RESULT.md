# Gourbin v3 Photon-Feedback OLIVIA Result

v3 photon-feedback OLIVIA status: passed.

v3 two-rate pilot status: passed.

v3 nine-case final array status: passed.

Final production status: passed for the v3 photon-feedback final-candidate run.

## Source And Manifest

- Source commit copied to OLIVIA for the clean smoke/pilot sequence: `0fd8c9e`.
- Source marker copied before final-array submission: `abfe6a2`.
- Final analysis and bundle evidence commit: `9cda6b7`.
- Branch: `codex/gourbin-v3-photon-feedback`.
- Remote source marker: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest/CODEX_SOURCE_COMMIT`.
- Manifest SHA256: `b9fd55394fc6c011bb78dae81f0bee4eab1d9d429a31e1f2b109b66597130737`.
- Manifest path: `gourbin_rrea_mc_pic_v3_photon_feedback_table_set/manifest.rrea_mc_pic_v3_photon_feedback.json`.

The final array used the already installed WarpX executable from the clean
v3 source build. The final analysis was rerun with commit `9cda6b7`, which
only relaxes the v3 photon-feedback validity check so photon feedback may
start after the first `1e17` threshold-crossing row as long as it is nonzero
over the full case history.

## Quota Snapshot

Latest pre-gate `cost` snapshot was saved on OLIVIA at:

`/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_cost_snapshot_v3_0fd8c9e.txt`

Summary from the snapshot:

- Allocation period: `2026.1`.
- Account: `nn9526k`.
- Available billing hours before the clean run sequence: `46594.22`.
- GPU hours used/requested: `0.00`.

Before the final array, `cost` was run again and saved at:

`/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_cost_snapshot_v3_final_array_abfe6a2.txt`

Summary from that snapshot:

- Available billing hours before final array: `46959.23`.

After the final array and analysis, a follow-up quota check reported:

- Available billing hours after final array: `46951.54`.
- Used billing hours: `148104.53`.
- Running billing hours: `1775.93`.
- Pending billing hours: `3168.00`.

## Gate 1: Build-Smoke

Status: passed.

- Slurm job ID: `1366206`.
- `sacct`: `1366206|warpx_amrex_build|COMPLETED|00:05:47||64G|16|1|0:0`.
- Batch peak RSS: `12507976K`.
- Installed executable: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz`.
- Build/smoke log: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_1366206.out`.
- Smoke output: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/olivia_amrex_build_smoke_1366206`.

Required log evidence found:

```text
Gourbin RREA coupling initialized: implicit conductivity Poisson
Gourbin RREA replacing WarpX electrostatic Poisson
Gourbin smoke checks passed
```

The build was double precision for fields and particles, MPI enabled, RZ geometry, OMP compute, openPMD off for the smoke executable.

## Gate 2: Deterministic v3 Photon-Feedback Smoke

Status: passed.

- Slurm job ID: `1366247`.
- `sacct`: `1366247|gourbin_v3_photon|COMPLETED|00:00:15||20G|8|1|0:0`.
- Smoke log: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_photon_1366247.out`.
- Summary JSON: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/v3_photon_feedback_smoke_1366247/v3_photon_feedback_smoke_summary.json`.

Summary status: `passed`.

Modes present and passing on 4 MPI ranks:

```text
brems_photon_creation
compton_recoil_electron
compton_scattered_photon_survives
photoelectric_low_energy_deposit
photoelectric_kinetic_electron
pair_production_electron_positron
photon_below_cutoff_deposit
positron_transport_and_thermalization
```

Each mode reported `poisson_replaced_count = 2` and the v3 manifest SHA above. Photon feedback and positron transport were enabled in the mode diagnostics.

## Gate 3: v3 Two-Rate Pilot

Status: passed.

- Slurm job ID: `1366257`.
- `sacct`: `1366257|gourbin_v3_2rate|COMPLETED|00:00:16||40G|8|1|0:0`.
- Pilot log: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_2rate_1366257.out`.
- Pilot output: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_two_rate_pilot_1366257`.
- Pilot summary: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_two_rate_pilot_1366257/v3_two_rate_pilot_summary.json`.
- Self-field analysis: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_two_rate_pilot_1366257/self_field_analysis/self_field_collapse_analysis.md`.

Pilot cases:

| Case | Classification | N_inst_e_real | Mean field fraction | Photon created weight | Photon interaction weight | Photon-seeded electron weight |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `rate_2.94e13` | `threshold_not_reached` | `1.686526100505952e12` | `0.9987188377977044` | `839575.8000000003` | `2076845.4000000139` | `2076845.4000000139` |
| `rate_2.94e21` | `no_self_field_collapse_at_1e17` | `4.047210676295721e17` | `0.9987188690382508` | `1.47294e12` | `1.47294e12` | `1.47294e12` |

The high-rate pilot crossed the `1e17` real-electron threshold and retained a near-unity acceleration-zone mean field fraction in this reduced pilot. This is pilot evidence only, not a final nine-case result.

## Gate 4: v3 Nine-Case Final Array

Status: passed.

- Slurm array job ID: `1368522`.
- Final run root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1368522`.
- Final analysis root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1368522/final_analysis`.
- Final analysis report: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1368522/final_analysis/self_field_collapse_analysis.md`.
- Final analysis JSON: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1368522/final_analysis/self_field_collapse_analysis.json`.
- Final analysis CSV: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1368522/final_analysis/self_field_collapse_analysis.csv`.

All nine Slurm array tasks completed with `COMPLETED` and exit code `0:0`.

Representative `sacct` lines:

```text
1368522_0|gourbin_v3_final|COMPLETED|00:00:20||112G|16|1|0:0
1368522_1|gourbin_v3_final|COMPLETED|00:00:21||112G|16|1|0:0
1368522_2|gourbin_v3_final|COMPLETED|00:00:20||112G|16|1|0:0
1368522_3|gourbin_v3_final|COMPLETED|00:00:20||112G|16|1|0:0
1368522_4|gourbin_v3_final|COMPLETED|00:00:20||112G|16|1|0:0
1368522_5|gourbin_v3_final|COMPLETED|00:00:24||112G|16|1|0:0
1368522_6|gourbin_v3_final|COMPLETED|00:00:24||112G|16|1|0:0
1368522_7|gourbin_v3_final|COMPLETED|00:00:25||112G|16|1|0:0
1368522_8|gourbin_v3_final|COMPLETED|00:00:22||112G|16|1|0:0
```

Peak WarpX RSS among the final-array tasks was about `403660K`; task-level
WarpX MaxRSS values were approximately `398200K`, `398600K`, `398376K`,
`403660K`, `398316K`, `398280K`, `398232K`, `398292K`, and `401712K`.

Final analysis status: `passed`.

At the `1e17` real-electron threshold, the threshold-reaching cases were
classified as `no_self_field_collapse_at_1e17`. The lower four rates did not
reach the threshold. Photon feedback was active over the full case histories;
the strongest case reached final photon-created weight `9.9521646e14`,
photon-interaction weight `3.37155966e15`, photon-seeded electron weight
`3.37155966e15`, and photon-seeded positron weight `1.7331594e14`.

## Superseded Debug Attempts

Earlier same-session attempts found and fixed two blockers before the clean gate sequence:

- `1365896`: failed early due v3 source-data SHA mismatch from CRLF/LF archive normalization.
- `1366083`: failed v3 smoke because schema-3 transport used the legacy `electron_ionization_air` lookup.
- `1366164` and `1366183`: pilot orchestration/analyzer attempts before the v3 table-class and pilot-window fixes.

These are superseded by the clean passing sequence `1366206`, `1366247`, and `1366257` from source commit `0fd8c9e`.

## Final Interpretation

The v3 photon-feedback final-candidate package ran through the OLIVIA
Slurm build-smoke, deterministic v3 smoke, two-rate pilot, and nine-case
final array. The final-array evidence supports a negative self-field-collapse
result at the `1e17` real-electron threshold for this v3 model: electron RREA
multiplication and photon-feedback counters were nonzero, but the solved
acceleration-zone field fraction remained near unity instead of collapsing.
