# Gourbin 2024 V3 Final Pilot Result

v3 final pilot status: passed.

This records the OLIVIA two-rate v3 photon-feedback pilot that gates the
nine-case final array. It is not a final science result.

- Pilot job ID: `1372125`
- Pilot scope: `rate_2.94e13`, `rate_2.94e21`
- Slurm state: `COMPLETED`
- Source commit: `ba30a3b`
- Executable SHA256: `9a78d136805d58b3a5e109c37c93d1b16d30eb1ff6acbbf38d330eecedf1dbde`
- Selected physics manifest SHA256: `29cb37bc67dea05c85e1d64a5be2d5fb114a6990a015a66bbaf20307a5e2c670`
- Selected v3 table manifest SHA256: `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21`
- Template manifest SHA256: `f51f05b87de213d5879004205cf60384f98a3ba95931225a82313edf6a4d9264`
- Slurm array family: `v3_pilot_1372125`
- Output directory: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_two_rate_pilot_1372125`
- Log stdout: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_pilot_1372125.out`
- Log stderr: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_pilot_1372125.err`

Strict analyzer output:

- Analyzer output directory: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_two_rate_pilot_1372125/self_field_analysis`
- Analyzer accepted cases: `2`
- `strict_final_issues`: empty for both pilot cases
- Table class: `rrea_per_particle_mc_pic_photon_feedback`
- Transport model: `rrea_mc_pic_v3_photon_feedback`
- Optical-depth guard: no strict transport abort observed in pilot artifacts
- Table energy guard: no guard-band violation observed in pilot artifacts

The next approved stage is a fresh archive deployment of this committed pilot
artifact followed by the nine-case final array with
`GOURBIN_V3_FINAL_APPROVED=1`.
