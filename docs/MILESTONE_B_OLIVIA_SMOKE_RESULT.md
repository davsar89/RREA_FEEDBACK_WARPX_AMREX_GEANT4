# Milestone B OLIVIA Smoke Result

Status: complete for Milestone B coupling evidence.

Reviewed source commit: `cffbde6` (`codex/gourbin-milestone-b`).
Bundle artifact tag: `gourbin-warpx-milestone-b-2026-06-23` after the
regenerated review bundle is committed.

## Scope

This ledger covers the Milestone B build-smoke and hardening checks only. It is
not a final Gourbin production run, it does not run the nine paper cases, and it
does not promote `amrex_final_physics_ready`.

Milestone B status:

- Coupling-ready: yes, for native seed injection, debug source feedback,
  diagnostics, checkpoint/restart, and adapter smoke.
- OLIVIA smoke: complete through Slurm.
- Final RREA physics: not ready; table-driven electron/photon transport remains
  Milestone C.

## Required Pre-Submission Checks

- Read `docs/OLIVIA_SSH_TOTP_GUIDE.md`.
- Read `docs/OLIVIA_CONNECTION_AND_2FA.md`.
- Read local `REMOTE_OLIVIA.md` without copying secrets into tracked files.
- Copied tracked local repository state to OLIVIA before building.
- Ran `cost` on OLIVIA before meaningful Slurm submissions.
- Submitted build, smoke, MPI uniqueness, restart, and adapter checks through
  Slurm only.

Quota snapshots used for the final passing jobs:

- Before final rebuild, 2026-06-23 02:45 CEST: `Available 1989.00` billing
  hours, `Pending 0.00`, `GPU hours 0.00`.
- Before final hardening, 2026-06-23 02:54 CEST: `Available 1983.82` billing
  hours, `Pending 0.00`, `GPU hours 0.00`.

## Build-Smoke Result

- Slurm job ID: `1340080`.
- State: `COMPLETED`, elapsed `00:07:48`, batch MaxRSS `12489252K`.
- Accounting: consumed `2.9` billing hours and `0.0` GPU hours.
- Standard RZ smoke: passed.
- Gourbin-enabled smoke: passed.
- Required log line present:
  `Gourbin RREA coupling initialized: implicit conductivity Poisson`.
- Required log line present:
  `Gourbin RREA replacing WarpX electrostatic Poisson`.
- Native seed count: `native_rrea_electrons_count=3`.
- Final reduced row included:
  `injected_macro_count=3`, `native_seed_particle_count=3`,
  `injected_physical_weight=6000000`, `hook_call_count=2`,
  `poisson_replaced_count=2`, `rho_pic_old_initialized=1`,
  `max_sigma=5.8025763027987914e-13`.

## Hardening Result

- Slurm job ID: `1340150`.
- State: `COMPLETED`, elapsed `00:00:11`, batch MaxRSS `134844K`.
- Accounting: consumed `0.0` billing hours and `0.0` GPU hours.
- MPI seed uniqueness passed for ranks `1`, `2`, and `4`.
- Each MPI seed-only run reported `injected_macro_count=3`,
  `native_particle_count=3`, and `injected_physical_weight=6000000`.
- Restart equivalence passed for `4` continuous steps versus
  `2 + checkpoint + restart + 2`.
- Restart comparison matched seed cursor, injected counts, native particle
  count, hook counters, Poisson replacement counters, and mesh-field norms in
  the reduced diagnostics.
- First-step `div_j_pic` guard passed with `rho_pic_old_initialized=1`.
- Adapter-layout regression passed with `gourbin.force_field_adapters=1` and
  `poisson_replaced_count=2`.

Superseded debugging jobs before the passing run exposed harness issues and were
not promoted: `1339841`, `1339889`, `1340018`, `1340039`, and `1340063`.

## Artifact Paths

- Remote repository snapshot: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_cffbde6`
- Installed WarpX executable: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz`
- Build-smoke Slurm stdout: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_1340080.out`
- Build-smoke Slurm stderr: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_1340080.err`
- Smoke output directory: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/olivia_amrex_build_smoke_1340080`
- Hardening Slurm stdout: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_b_hardening_1340150.out`
- Hardening Slurm stderr: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_b_hardening_1340150.err`
- Hardening output directory: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/milestone_b_hardening_1340150`
- Hardening report JSON: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/milestone_b_hardening_1340150/milestone_b_hardening_report.json`
