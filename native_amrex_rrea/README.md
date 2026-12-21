# Native RREA Coupling

This directory holds the AMReX field/fluid library and the WarpX RZ overlay of
the production capture path. `RreaAmrexAdvance` owns the mesh update: the
low-energy carriers move by conservative face fluxes, and the RZ TM Maxwell
field (the only production field path) consumes the same face current, against
which the particle plus fluid charge is checked cell by cell before each outer
step is published. `RreaWarpXCoupling` binds this state to WarpX particle
containers, diagnostics and checkpoints.

What the coupling computes and why is in
`docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`. `docs/RREA_RERUN_GUIDE.md`
(Before a run) gives the build, which compiles this overlay in place on the
pinned WarpX submodule; with `-DRREA_AMREX_BUILD_TESTS=ON` every smoke here is
a `ctest` test, and a change is trusted only after a clean `ctest` pass.
