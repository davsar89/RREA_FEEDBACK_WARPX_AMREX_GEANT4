# Gourbin Final OLIVIA Run Result

Final OLIVIA run status: passed.
All nine cases status: passed.

Date: 2026-06-24 CEST.

## Scope

This evidence records the completed v2 nine-case final-candidate
Gourbin/WarpX self-field run on OLIVIA. The run used source-built WarpX RZ with
the Gourbin AMReX implicit conductivity-Poisson replacement, native
`rrea_electrons`, split low-energy mesh sources, and the v2 per-particle
electron RREA MC/PIC table manifest.

Photon feedback is intentionally disabled in this v2 package and is not claimed
by this evidence. The supported claim is v2 no-photon-feedback electron RREA
MC/PIC with self-consistent AMReX/WarpX field feedback.

## Provenance

- Simulation source commit: `0c5c86a`.
- Build-smoke Slurm job: `1365241`, passed with exit code `0:0`.
- Final nine-case Slurm array job: `1365285`.
- Production table manifest SHA256:
  `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d`.
- Remote root:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke`.
- Final run root:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_self_field_final_1365285`.
- Final analysis root:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_self_field_final_1365285/self_field_analysis`.
- Slurm logs:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_final_1365285_<task>.out`
  and `.err`.

## Quota Snapshots

Before final array submission, `cost` was captured after the successful
`0c5c86a` build-smoke:

- Available: `45965.93`.
- Running: `1408.05`.
- Pending: `5280.00`.
- Used: `147346.02`.

After final array completion, `cost` reported:

- Available: `45967.56`.
- Running: `1404.60`.
- Pending: `5280.00`.
- Used: `147347.84`.

## Slurm Results

All nine array tasks completed with exit code `0:0`.

| Task | Rate `s^-1` | State | Elapsed | WarpX step elapsed | MaxRSS |
| --- | ---: | --- | ---: | ---: | ---: |
| `1365285_0` | `2.94e13` | `COMPLETED` | `00:00:18` | `00:00:12` | `399076K` |
| `1365285_1` | `2.94e14` | `COMPLETED` | `00:00:17` | `00:00:12` | `397244K` |
| `1365285_2` | `2.94e15` | `COMPLETED` | `00:00:18` | `00:00:13` | `401680K` |
| `1365285_3` | `2.94e16` | `COMPLETED` | `00:00:23` | `00:00:14` | `397360K` |
| `1365285_4` | `2.94e17` | `COMPLETED` | `00:00:22` | `00:00:13` | `401816K` |
| `1365285_5` | `2.94e18` | `COMPLETED` | `00:00:23` | `00:00:14` | `400768K` |
| `1365285_6` | `2.94e19` | `COMPLETED` | `00:00:24` | `00:00:15` | `400760K` |
| `1365285_7` | `2.94e20` | `COMPLETED` | `00:00:25` | `00:00:15` | `397996K` |
| `1365285_8` | `2.94e21` | `COMPLETED` | `00:00:29` | `00:00:20` | `397360K` |

## Artifacts

- Case directories:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_self_field_final_1365285/rate_2.94e13`
  through `rate_2.94e21`.
- Per-case reduced diagnostics: `gourbin_reduced.csv`.
- Per-case mesh diagnostics and provenance are under each case directory.
- Final threshold analysis JSON:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_self_field_final_1365285/self_field_analysis/self_field_collapse_analysis.json`.
- Final threshold analysis CSV:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_self_field_final_1365285/self_field_analysis/self_field_collapse_analysis.csv`.
- Local summary CSV/JSON:
  `docs/self_field_collapse_1e17_summary.csv` and
  `docs/self_field_collapse_1e17_summary.json`.

## Decision

The final nine-case OLIVIA run passed. The self-field collapse classification
is recorded in `docs/GOURBIN_SELF_FIELD_COLLAPSE_1E17_FINAL_REPORT.md`.

The v2 final-candidate run shows electron RREA multiplication and
self-consistent field updates, but no self-field collapse at the
`1e17` instantaneous real-electron threshold. The strongest final case reached
`N_inst_e_real = 4.409587127349745e21`, with mean acceleration-zone field
fraction `0.9985855376241828`, minimum field fraction `0.6803623334864601`,
and zero acceleration volume below half field.
