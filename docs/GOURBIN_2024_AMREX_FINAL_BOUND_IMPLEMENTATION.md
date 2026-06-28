# Gourbin 2024 AMReX Final-Bound Implementation

This document records the implementation boundary for the final-bound
Gourbin/Celestin 2024 self-quenching path.

## Non-Final Paths

The reduced NumPy RZ evaluator and the PyWarpX native feedback attempt remain
non-final.  They may be used for comparison or plumbing checks, but they cannot
promote a final paper result because they do not make AMReX/WarpX own the
conductivity-coupled field solve.

## Final Path

The final path is a source-built WarpX/AMReX executable with the
`native_amrex_gourbin` C++ overlay compiled in.  The prepared WarpX source is
created by:

```bash
python scripts/prepare_gourbin_warpx_source.py \
  --warpx-source /path/to/WarpX-26.06 \
  --output-dir /path/to/WarpX-26.06-gourbin \
  --overlay-dir native_amrex_gourbin \
  --force
```

The prepared tree adds `Source/Gourbin`, links
`gourbin_amrex_field_solver`, installs a seed-injection hook in
`WarpX::Evolve`, and calls
`gourbin::warpx::GourbinWarpXCoupling::BeforeFieldSolve` from
`WarpX::ComputeSpaceChargeField`.  When `gourbin.enable = 1` and
`gourbin.replace_warpx_poisson = 1`, that hook replaces the default
electrostatic Poisson solve with the AMReX implicit-conductivity solve.

Low-energy species are mesh fields only.  The final templates use native WarpX
species `rrea_electrons`, `rrea_photons`, and `rrea_positrons`; they do not use
particle `positive_ions` or `negative_ions`.  The old single
`IonizationSourceRate()` path is only a standalone compatibility alias.  Coupled
code writes split sources:

```text
S_low_electron
S_positive_ion
S_direct_negative_ion
rho_fluid = qe * (n_pos - n_neg - ne_low)
```

## Current Coupling Boundary

The current active path is the v4 source-built WarpX/AMReX transport candidate.
It uses native WarpX high-energy electrons, photons, and positrons; AMReX mesh
fields for low-energy electrons and ions; split source bookkeeping;
conductivity-coupled Poisson field feedback; and schema-4 interaction tables.
The calibrated v4 defaults are carried by the selected manifest, including
`hard_moller_mfp_scale = 80.0` and
`electron_collision_loss_scale = 1.642`.

Debug sensitivity flags and old fixed-source shortcuts are not part of the
normal final path.  They remain diagnostic-only and are rejected by final
validation.

## Pre-OLIVIA Gate

Before any OLIVIA final run, run the validators and generate a fresh review
bundle only if that job or reviewer explicitly requires one:

```bash
python scripts/generate_gourbin_amrex_final_templates.py
python scripts/validate_gourbin_amrex_final_requirements.py
```

Generated line-numbered bundles such as
`docs/GOURBIN_2024_AMREX_CODE_BUNDLE.md` are intentionally not kept as active
tracked artifacts by default.  Regenerate them on demand and remove them after
review unless they are being committed as a specific evidence artifact.
