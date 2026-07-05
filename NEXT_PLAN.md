# Next Plan

This file tracks the current next steps for the active WarpX/AMReX RREA
workflow.

## Current State

- Active model: full transport, defined by the interaction tables
  `rrea_transport_tables/manifest.json` (the single supported physics).
- 2026-07 transport fixes: all transport scales are physical defaults
  (`hard_moller_mfp_scale = 1.0`, `electron_collision_loss_scale = 1.0`,
  `electron_scattering_theta_scale = 1.0`); the loader rejects non-unity
  values.  The four defects the old 80/0.15/0.5 calibration compensated
  (double-counted field work, memoryless screening, slab Poisson metric,
  Wentzel tail) are fixed and validated — see `docs/PHYSICS_FIX_2026_07.md`.
  All pre-fix profiled results (E0 calibrations, quench/no-collapse claims)
  are superseded shakedowns and must be rerun before being cited.
- Current OLIVIA product run (post scattering-review physics):
  `runs_rrea/profiled_video_500us_olivia_E90_newphys_1474408`.
- Last local long-time run (pre scattering-review physics, superseded —
  kept only until a newphys local rerun replaces it):
  `runs_rrea/profiled_native_ion_drift_100us_video_local_E90_1e14_no_cloud_full_retry1`
  and its `_partial_preview/rendered_video_incremental`.
- 2026-07-04 disk cleanup: all other pre-fix OLIVIA video runs and
  calibration-era local probe runs were deleted; `runs_rrea/` retains only the
  newphys run, the `fix_validation_*` evidence runs, the density-check and
  photon-absorption evidence, and the run pair above.

## Immediate Work

1. Let the current local `E0 = 90 kV/m`, `1e14` represented-electron,
   no-cloud-closure run continue while memory stays comfortable.
2. Periodically update compact preview videos with
   `scripts/update_rrea_profiled_video_preview.py`; overwrite previous MP4s
   rather than creating new timestamped copies.
3. Keep positive-ion render color limits explicit, currently using a visible
   range such as `log10(n_pos) = 0..20` for diagnostics unless a different scale
   is intentionally chosen.
4. Continue using compact evidence only: `rrea_reduced.csv`, command JSON,
   small summaries, frame metadata, preview PNGs, MP4s, and light-curve plots.
   Avoid copying or preserving full `rrea_diag` trees.
5. If a true upper-boundary flux is needed, add a native diagnostic that counts
   energetic electrons crossing a named altitude plane. The current top-layer
   light curve is an occupancy proxy, not a plane-crossing flux.

## Validation Checks To Keep Current

Run locally unless OLIVIA is explicitly requested or the local machine is
uncomfortable:

```powershell
python scripts\validate_rrea_full_transport_tables.py
python -m py_compile scripts\update_rrea_profiled_video_preview.py
```

After changing `native_amrex_rrea/warpx_overlay`, reprepare the local WarpX
source tree and force the RREA object/library/executable rebuild as described
in `AGENTS.md`.

## Documentation Hygiene

- Keep `README.md`, `docs/README.md`, `docs/RREA_RERUN_GUIDE.md`, and
  `docs/CURRENT_PROFILED_RUN_STATUS.md` aligned with the current v4 path.
- Treat old v2/v3 reports and milestone documents as historical evidence only.
- Generate line-numbered code bundles on demand with Python scripts, then remove
  generated bundles after review unless the user explicitly wants them tracked.
- Do not restore old root patch files, patch bundles, or raw video frame dumps
  unless a reviewer asks for a specific artifact.

## OLIVIA

Use OLIVIA only when explicitly requested or when local resources are not
comfortable. Before any OLIVIA job:

1. Read `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`,
   `docs/OLIVIA_SSH_TOTP_GUIDE.md`, `docs/OLIVIA_CONNECTION_AND_2FA.md`, and
   local `REMOTE_OLIVIA.md`.
2. Copy committed source with `git archive HEAD`.
3. Run `cost`.
4. Run `dusage`.
5. Submit through Slurm only.
