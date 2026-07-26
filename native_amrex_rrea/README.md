# Native RREA Coupling

This directory contains the AMReX field/fluid library and the WarpX 26.06 RZ
overlay used by the production capture path.

`RreaAmrexAdvance` owns the mesh update: low-energy carrier transport by
conservative face number fluxes, the physical face current and conductivity
built from the same upwind donors, and the semi-implicit conductivity-Poisson
solve. `RreaWarpXCoupling` binds it to WarpX particle containers, fields,
diagnostics, and checkpoint state, and synchronizes the solved fields back to
WarpX.

Runtime geometry, atmosphere, field profile, source, timestep, and diagnostics
are input-driven. What the coupling computes and why is documented in
`docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`; the transport and physics
contracts it must satisfy — including that engine-physics numbers come only
from the real capture driver — are in `AGENTS.md`.

## Build and checks

Use `scripts/prepare_rrea_warpx_source.py` to create a prepared source tree
from pristine WarpX 26.06 and this overlay. Build products stay outside the
repository.

Building the native targets with `-DRREA_AMREX_BUILD_TESTS=ON` registers every
smoke in this directory as a `ctest` test. Building them is not running them:
run `ctest` and require a clean pass before trusting a change.
