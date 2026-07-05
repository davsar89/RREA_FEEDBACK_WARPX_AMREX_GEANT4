# Milestone C Local Validation Result

Status: passed for local/static and AMReX overlay checks.

Environment:

- Host workspace: `F:\WarpX`
- WSL workspace: `/mnt/f/WarpX`
- AMReX tag: `26.06`
- WarpX tag prepared: `26.06`

Checks run:

- Python compilation:
  `generate_rrea_amrex_final_templates.py`,
  `generate_rrea_amrex_code_bundle.py`,
  `validate_rrea_amrex_final_requirements.py`,
  `validate_rrea_milestone_c_transport.py`, and
  `run_rrea_milestone_c_transport_smoke.py`.
- Final templates regenerated for all nine rates with
  `rrea.interaction_table_manifest`, RNG seed, native species, and no debug
  fixed source.
- `scripts/validate_rrea_milestone_c_transport.py` passed.
- `scripts/validate_rrea_amrex_final_requirements.py` passed in default
  mode.
- `scripts/validate_rrea_amrex_final_requirements.py --require-final-physics`
  failed as intended because OLIVIA Milestone C validation is pending.
- AMReX 26.06 configured, built, and installed locally under ignored `tmp/`.
- `native_amrex_rrea` configured and built against AMReX 26.06 with
  `RREA_AMREX_BUILD_TESTS=ON`.
- `rrea_interaction_tables_smoke` passed with manifest SHA256
  `84035ba2d0d3c3f3041897fa93916a72bd8c69630dd8f1b2e1887fb49a48cd5a`.
- `rrea_amrex_standalone --mode=smoke` passed with a tiny two-step run.
- `scripts/prepare_rrea_warpx_source.py` prepared a WarpX 26.06 source copy
  under ignored `tmp/`; Windows Python hit symlink/path copy limitations, but
  WSL Python completed successfully.
- WarpX 26.06 configure-only pass with `RREA_AMREX_OVERLAY` succeeded.

Not run locally:

- Full WarpX executable build.
- Native WarpX Milestone C transport smoke.
- OLIVIA Slurm smoke.
- Two-rate final-candidate pilot.

Production status:

Final production remains blocked until OLIVIA Milestone C smoke passes and the
two-rate pilot evidence is added.
