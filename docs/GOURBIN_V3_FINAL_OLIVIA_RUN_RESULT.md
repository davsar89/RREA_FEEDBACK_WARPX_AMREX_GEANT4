# Gourbin 2024 V3 Final OLIVIA Run Result

v3 final OLIVIA run status: passed.
All nine v3 final cases status: passed.

This records the completed schema-3 v3 electron/photon/positron
photon-feedback MC/PIC final-array run on OLIVIA. The strict postrun analyzer
and summarizer accepted the run family; this document does not supersede the
per-case reduced CSVs and provenance files.

- Final array job ID: `1372150`
- Slurm array family: `v3_final_1372150`
- Slurm state: all array tasks `COMPLETED`, exit `0:0`
- Source commit: `e0c76dc`
- Executable SHA256: `9a78d136805d58b3a5e109c37c93d1b16d30eb1ff6acbbf38d330eecedf1dbde`
- Selected physics manifest SHA256: `29cb37bc67dea05c85e1d64a5be2d5fb114a6990a015a66bbaf20307a5e2c670`
- Selected v3 table manifest SHA256: `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21`
- Template manifest SHA256: `f51f05b87de213d5879004205cf60384f98a3ba95931225a82313edf6a4d9264`
- Diagnostic cadence: `167` steps for native reduced/mesh diagnostics and WarpX `diag1`
- Output directory: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1372150`
- Analysis directory: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1372150/self_field_analysis`

Strict postrun summary:

- Summary status: `passed`
- Expected case count: `9`
- `threshold_not_reached`: `4`
- `no_self_field_collapse_at_1e17`: `5`
- `invalid_run`: `0`
- Strict final issues: `none`
- Decision: no self-field collapse was observed at the `1e17` real-electron threshold in the completed v3 final runs.

The earlier final-array attempt `1372131` failed closed because dense
per-10-step mesh diagnostics hit OLIVIA storage quota. It is retained only as
failure evidence and is not part of the selected final result family.
