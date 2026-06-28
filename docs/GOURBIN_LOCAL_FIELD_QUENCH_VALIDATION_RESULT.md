# Gourbin Local Field-Quench Validation Result

Local field-quench validation status: passed.

Date: 2026-06-24 CEST.

## Scope

This evidence records the OLIVIA validation of the local field-quench
diagnostics and gated cloud-current closure added after the v3
photon-feedback run. It is not final production and it does not replace the
v2/v3 nine-case results. Its purpose is to prove that the local discharge
closure reproduces the expected Maxwell relaxation scale and that source and
fluid-charge balance diagnostics are active.

## Source And Remote Copy

- Source commit copied to OLIVIA: `c9ea8bb`.
- Branch: `codex/gourbin-v3-photon-feedback`.
- Remote root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke`.
- Remote source directory:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest`.
- Remote source marker:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest/CODEX_SOURCE_COMMIT`.

Committed source was copied with `git archive HEAD`, leaving ignored secrets,
local build outputs, and untracked root patch files out of the remote source
tree.

## Quota Snapshot

The OLIVIA `cost` command was run before Slurm submission and saved at:

`/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_cost_snapshot_c9ea8bb.txt`

Snapshot summary:

- Allocation period: `2026.1`.
- Account: `nn9526k`.
- Available billing hours before submission: `47633.35`.
- Used billing hours: `148340.47`.
- Running billing hours: `1914.18`.
- Pending billing hours: `2112.00`.
- GPU usage/request: `0.00`.

## Gate 1: Build-Smoke

Status: passed.

- Slurm job ID: `1369697`.
- `sacct`: `1369697|warpx_amrex_build|COMPLETED|00:05:55||64G|16|1|0:0`.
- Batch peak RSS: `12433292K`.
- Installed executable:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz`.
- Build log:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_1369697.out`.
- Build stderr:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_1369697.err`.
- Gourbin smoke output:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/olivia_amrex_build_smoke_1369697/gourbin_smoke.out`.

Required log evidence found:

```text
Gourbin RREA coupling initialized: implicit conductivity Poisson
Gourbin RREA replacing WarpX electrostatic Poisson
native_rrea_electrons_count=3
Gourbin smoke checks passed
```

The build-smoke compiled the source-built WarpX RZ executable with MPI enabled,
double precision fields, double precision particles, OMP compute, and the
Gourbin AMReX overlay linked.

## Gate 2: Local Field-Quench Validation

Status: passed.

- Slurm job ID: `1369712`.
- `sacct`: `1369712|gourbin_local_quench|COMPLETED|00:00:18||20G|8|1|0:0`.
- Batch peak RSS: `260268K`.
- Output directory:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_field_quench_validation_1369712`.
- Summary JSON:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_field_quench_validation_1369712/local_field_quench_validation_summary.json`.
- Slurm log:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_local_quench_1369712.out`.

Validation acceptance from the summary:

```text
cloud_abs_e_fraction matches backward-Euler Maxwell relaxation within 1%
```

Uniform low-energy electron-density cases:

| `ne_low` `m^-3` | Expected `E/E0` | Observed `E/E0` | Relative error |
| ---: | ---: | ---: | ---: |
| `1.0e13` | `0.9990956732051641` | `0.9990504783390043` | `4.523577408242458e-05` |
| `1.0e14` | `0.9909952693793509` | `0.990547167430283` | `0.00045217365098876766` |
| `1.0e15` | `0.913682986171314` | `0.9095682974387213` | `0.004503409601436203` |

Additional diagnostics reported by the validation run:

- `cloud_current_closure_enabled = 1`.
- `cloud_current_closure_count = 21`.
- `S_low_electron`, `S_positive_ion`, and `S_direct_negative_ion` balance
  relative errors were `0`.
- `rho_fluid_charge_balance_relative_error = 0`.
- Photon-feedback diagnostic flag remained enabled for the v3 source path.
- Table manifest SHA256:
  `b9fd55394fc6c011bb78dae81f0bee4eab1d9d429a31e1f2b109b66597130737`.

## Interpretation

This validation corrects the earlier global-radius collapse-threshold framing:
the new evidence validates named local field metrics and a gated discharge
closure, rather than treating a full 1.2 km radius mean field as a physical
channel-quench threshold. A future threshold search must report the first
`E/E0 <= 0.9` crossing for an explicit metric such as `r <= 42 m`,
`r <= 100 m`, `sigma`-weighted field fraction, or `ne_low`-weighted field
fraction.
