# Gourbin v3 Photon-Feedback Implementation

Implementation status: source implemented, local static validation passed.

v3 is separate from the completed v2 no-photon-feedback result. It adds a
schema-3 interaction-table path, photon-feedback transport, positron creation,
channel-specific diagnostics, and separate v3 smoke/pilot/final launchers.

Implemented source paths:

- `gourbin_rrea_mc_pic_v3_photon_feedback_table_set/`
- `scripts/run_gourbin_v3_photon_feedback_smoke.py`
- `cluster/olivia/slurm_gourbin_v3_photon_feedback_smoke.sbatch`
- `cluster/olivia/slurm_gourbin_v3_two_rate_pilot.sbatch`
- `cluster/olivia/slurm_gourbin_v3_self_field_final_array.sbatch`
- `cases/gourbin_2024/amrex_smoke/gourbin_v3_photon_feedback/`
- `cases/gourbin_2024/amrex_final_templates_v3_photon_feedback/`

Native transport additions:

- Electrons create brems photons when schema-3 photon feedback is active.
- Photons can Compton scatter, photoabsorb, or pair-produce.
- Pair production creates both electron and positron secondaries when above
  cutoff.
- Low-energy electron products enter AMReX mesh sources; high-energy products
  become native WarpX particles.
- Positrons are transported and thermalized/deposited when below cutoff.
- Reduced diagnostics include photon-feedback and positron counters.

Promotion status:

This document does not claim final production. v3 final promotion requires
OLIVIA v3 smoke, v3 two-rate pilot, explicit approval for the nine-case array,
final analysis, and strict validation with `--require-final-physics
--require-photon-feedback`.

Local validation performed:

- v3 table builder and validator compile and pass.
- Generic production-table validation passes for both v2 and v3 manifests.
- Standalone AMReX `gourbin_interaction_tables_smoke` builds locally and passes
  for both the v2 and v3 manifests.
- `scripts/validate_gourbin_amrex_final_requirements.py --require-photon-feedback`
  passes against `cases/gourbin_2024/amrex_final_templates_v3_photon_feedback`.
- Strict v3 final validation still fails until OLIVIA and final-analysis
  evidence are recorded, as intended.

Local limitation:

A Windows-local WarpX configure attempt did not reach overlay compilation
because the prepared WarpX configure tried to build/fetch an internal AMReX tree
and failed in generated AMReX build-info file creation. The source-built WarpX
compile remains the OLIVIA Slurm build-smoke gate.
