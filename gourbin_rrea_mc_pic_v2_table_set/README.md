# Gourbin RREA MC/PIC v2 table set

This package is a replacement **physics-coefficient table set** for the Gourbin WarpX/AMReX RREA work.

It is intentionally split into two parts:

1. `mc_tables/` and `manifest.rrea_mc_pic_v2.json` are for the realistic per-particle Monte Carlo/PIC electron avalanche model.
2. `compatibility/` is a five-table compatibility export for the current scalar table interface. It is better behaved than the previous smoke/final-candidate scalar set, but it is **not** enough by itself to claim validated RREA multiplication.

Photon feedback is disabled in this set. Bremsstrahlung and photon-interaction compatibility MFPs are finite but enormous.

## Required code behavior

A proper no-photon RREA simulation must:

- push native `rrea_electrons` particle by particle;
- gather local `E` from WarpX/AMReX fields;
- evolve each particle energy and pitch angle using local `E_parallel`, effective drag, and multiple scattering;
- create low-energy mesh electrons from collisional energy loss divided by `W_air=33.97 eV`;
- sample hard Moller knock-on secondaries from `electron_hard_moller_mfp_air.csv` and `electron_moller_secondary_cdf_air.csv`;
- create native kinetic secondaries only when they remain above the high-energy cutoff;
- demote thermalized particles to `ne_low`;
- classify runaway based on `E_parallel > electron_effective_drag_air(E) / e`, with density scaling.

The current aggregate active-weight scaffold must be replaced before calling the result physical RREA multiplication.
