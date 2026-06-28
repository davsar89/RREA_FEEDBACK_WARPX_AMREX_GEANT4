# Gourbin AMReX Field Solver Overlay

This directory is the final-bound native field-solver implementation area for
the Gourbin/Celestin 2024 RREA self-quenching work.

It is intentionally separate from the legacy reduced Python model.  The final
path must be compiled into a source-built WarpX/AMReX executable and must not
use particle-only external fields or Python-side field collapse overwrites.

## Solver Contract

- Geometry: RZ, `0 <= r <= 1200 m`, `0 <= z <= 3000 m`.
- Initial acceleration field: `Ez = -400000 V/m` for `0 <= z <= 400 m`, zero
  above.
- High-energy macro-particles are native WarpX particles with deposition
  enabled.
- Low-energy charged species are AMReX mesh fields:
  `ne_low`, `n_pos`, `n_neg`, plus `rho_fluid`.
- High-energy species in final-bound WarpX decks are native
  `rrea_electrons`, `rrea_photons`, and `rrea_positrons`; positive and
  negative ions are not particle species in the final template.
- Avalanche events are split into mesh source terms:
  `S_low_electron`, `S_positive_ion`, and `S_direct_negative_ion`.
- Conductivity is computed as
  `sigma = e * (mu_e * ne_low + mu_pos * n_pos + mu_neg * n_neg)`.
- The first final-bound field update is implicit conductivity-Poisson:
  `div[(eps0 + dt*sigma) grad(phi)] = -rho_old + dt div(J_pic)`,
  followed by `E = -grad(phi)`.

The review-facing field integration point is still
`gourbin::GourbinAmrexAdvance`, but final-bound WarpX builds call it through
`gourbin::warpx::GourbinWarpXCoupling::BeforeFieldSolve`. That coupling binds
RZ `phi_fp`, `rho_fp`, `Er`, and `Ez`, accumulates high-energy ionization
events into split mesh sources, adds `rho_fluid` to PIC charge, and replaces
the default electrostatic Poisson solve when
`gourbin.replace_warpx_poisson = 1`.

`IonizationSourceRate()` remains only as a deprecated compatibility alias for
standalone source-driven tests. New coupled code must use
`LowElectronSourceRate()`, `PositiveIonSourceRate()`, and
`DirectNegativeIonSourceRate()`.

## Build Integration

This overlay builds as a static AMReX library.  Use
`scripts/prepare_gourbin_warpx_source.py` to copy a pristine WarpX 26.06 source
tree, copy `warpx_overlay/Source/Gourbin` into it, and apply the CMake/source
hooks. The pristine WarpX checkout is never modified in place.

The repository-level Python driver and Slurm wrapper deliberately refuse final
execution until the pre-OLIVIA review bundle exists.
