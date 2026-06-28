# Gourbin Production Table Review

Production table review status: passed.

Scope: passed for final-candidate electron RREA multiplication with native
WarpX electrons and AMReX low-energy conductivity feedback. Photon feedback is
explicitly disabled in this table set, so any final claim about photon-driven
feedback remains blocked until a reviewed photon-coupled table set is added.

## Manifest

- Path: `gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json`
- SHA256: `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d`
- Schema: `2`
- Table class: `rrea_per_particle_mc_pic_no_photon_feedback`
- Review status: `candidate_v2_physics_upgrade`
- Medium: `dry_air_near_sea_level`
- Reference density: `0.00120479 g/cm3`
- W value for ion-pair conversion: `33.97 eV`
- Energy range: `1.0e3` to `1.0e9 eV`
- Interpolation: log-log for positive energy tables; log-energy/CDF interpolation for Moller secondaries
- Extrapolation: forbidden
- Photon feedback: `disabled`

## Table Findings

| Table | Rows | Independent variable range | Value range | Units | SHA256 | Verdict |
| --- | ---: | --- | --- | --- | --- | --- |
| `electron_collision_loss_air` | 133 | `1.0e3` to `1.0e9 eV` | `2.16e5` to `5.8e6` | `eV_per_m` | `d85a290b7dbba342e996ddc537a37baa9139495d1f0a1fd61f5c8480672f1c9f` | accepted for W-air ion-pair source |
| `electron_effective_drag_air` | 133 | `1.0e3` to `1.0e9 eV` | `2.84e5` to `1.2e7` | `eV_per_m` | `7ec7bf83bd133e6c057f02802d9c9c6192c4eabe8dd1d0ec4e1b519033ab5abe` | accepted for runaway energy update and thresholding |
| `electron_ion_pair_mfp_air` | 133 | `1.0e3` to `1.0e9 eV` | `5.85689655172e-6` to `1.57268518519e-4` | `m` | `1fc3f39731502ecb455631783614f48c0a5c8b2ed040807e7dce1e31885e86bc` | accepted as derived ion-pair diagnostic MFP |
| `electron_hard_moller_mfp_air` | 133 | `1.0e3` to `1.0e9 eV` | `38.0` to `1.0e12` | `m` | `9c9fc235330a8b2fa46430641d726157716008f41f9bbc6c5fdcfe60bd0170e6` | accepted for hard kinetic secondary sampling |
| `electron_elastic_transport_mfp_air` | 133 | `1.0e3` to `1.0e9 eV` | `1.0e-5` to `2.0e5` | `m` | `d9d7c910bc4acc9a534a46fbc70891906424dd75da26ebf3a280d2935762fc31` | accepted as elastic transport proxy |
| `electron_multiple_scattering_air` | 133 | `1.0e3` to `1.0e9 eV` | `7.7924962342e-4` to `3.90204868116e2` | `rad_per_sqrt_m` | `c4e3b99d00f123b5d912d6bdc2a4e07af6a5b97f3be0f84b4444e27a266f08e6` | accepted for pitch-angle diffusion smoke/final-candidate |
| `electron_moller_secondary_cdf_air` | 2261 | primary `1.0e3` to `1.0e9 eV` | secondary `1.0` to `9.98005984044e5 eV` | `eV` | `864e5dfb392bdb610ce55909924afe1277a8a3631307b8652edd4fc94761c1c8` | accepted after enforcing secondary energy below primary |
| `electron_runaway_threshold_air` | 12 | density ratio `0.05` to `2.0` | `1.42e4` to `5.68e5` | `V_per_m` | `03ef4e933642ffb885771a6f80b458351027b2d2aba17e914571c6caa625d127` | accepted for density-scaled runaway threshold |

## Review Notes

- The compatibility manifest under `gourbin_rrea_mc_pic_v2_table_set/compatibility/`
  is intentionally not production-class and must not be used for final decks.
- The runtime table loader now supports schema v2, verifies SHA256 hashes,
  rejects unsorted or nonpositive grids, rejects out-of-range lookups, and
  rejects Moller CDF rows where `secondary_energy_eV >= primary_energy_eV`.
- The first CDF group was corrected so cutoff-energy primaries cannot emit
  impossible above-primary secondaries.
- Final templates must pin the v2 manifest path above and use
  `gourbin.transport_model = rrea_mc_pic_v2_no_photon_feedback`.
- This review authorizes the v2 no-photon-feedback electron RREA MC/PIC
  final-candidate workflow. It does not authorize photon-feedback claims.
- The two-rate pilot and the nine-case OLIVIA array subsequently passed using
  this manifest; the final evidence is recorded in
  `docs/GOURBIN_TWO_RATE_PILOT_RESULT.md` and
  `docs/GOURBIN_FINAL_OLIVIA_RUN_RESULT.md`.

## Decision

The v2 table manifest is acceptable for the completed final-candidate
no-photon-feedback electron RREA MC/PIC workflow. The completed nine paper-rate
OLIVIA run should still be interpreted only within that scope: native electron
transport, AMReX/WarpX self-consistent field feedback, and photon feedback
disabled.
