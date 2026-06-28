# Historical Gourbin 2024 V3 Final Path Status

Status: historical v3 photon-feedback path executed on OLIVIA; post-fix
pilot, nine-case final array, and strict postrun analysis passed for that
older selected model.

Current active selector:

`cases/gourbin_2024/final_selected_physics_manifest.json`

The active selector now points to the v4 full-transport candidate path. This
document is retained only as historical v3 evidence.

Historical v3 selected physics:

- Transport model: `rrea_mc_pic_v3_photon_feedback`
- Table class: `rrea_per_particle_mc_pic_photon_feedback`
- Table manifest SHA-256: `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21`
- Transport guard cap: `8192` subcycles at target optical depth `0.05`
- Active final diagnostic cadence: sparse reduced/field snapshots every `167`
  steps for the 668-step campaign, plus final WarpX dump, to avoid OLIVIA
  storage-quota failure from per-10-step mesh diagnostics.
- Expected cases: `rate_2.94e13` through `rate_2.94e21`
- Threshold: `1e17` instantaneous real electrons

Legacy final-looking reports, v2 wrappers, and pre-hardening v3 result docs were moved under:

- `docs/legacy_nonfinal/pre_v3_final_hardening/`
- `docs/legacy_nonfinal/pre_olivia_v3_final_result/`
- `docs/legacy_nonfinal/early_reproduction_plans/`
- `cluster/olivia/legacy_nonfinal/v2_no_photon_feedback/`
- `cases/gourbin_2024/legacy_nonfinal/`

OLIVIA execution is complete for the accepted final array. Pilot `1372117`
failed closed because the previous v3 photon table produced nanometer-to-micron
photon mean free paths and exceeded the strict optical-depth subcycle cap. The
active table set was corrected to use archived NIST XCOM mass attenuation
converted to inverse meters at the archived dry-air density before the accepted
pilot and final array were launched.

Post-fix pilot `1372125` passed for `rate_2.94e13` and `rate_2.94e21` with
strict analyzer issues empty. The first nine-case final-array attempt,
`1372131`, failed closed before completion because OLIVIA reported disk quota
exceeded while writing dense `gourbin_diag/step*` mesh diagnostics. That failed
array is not final evidence. The active path was updated to sparse diagnostics.

Final array `1372150` completed all nine cases with Slurm exit `0:0`. Strict
postrun summarization passed with four rates below the `1e17` instantaneous
real-electron threshold and five threshold-crossing rates classified as
`no_self_field_collapse_at_1e17`.
