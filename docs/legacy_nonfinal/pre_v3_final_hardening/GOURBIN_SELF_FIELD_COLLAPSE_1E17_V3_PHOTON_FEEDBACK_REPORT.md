# Gourbin Self-Field Collapse at 1e17, v3 Photon Feedback

v3 final analysis status: passed.

This report is the v3 photon-feedback final analysis. It is separate from the
completed v2 no-photon-feedback conclusion.

## Scope

- Model: v3 photon-feedback final candidate.
- Field ownership: WarpX/AMReX with implicit conductivity Poisson replacement.
- Kinetic species: native `rrea_electrons`, `rrea_photons`, and `rrea_positrons`.
- Mesh species: split low-energy electrons, positive ions, negative ions, and
  conductivity fields.
- Manifest SHA256: `b9fd55394fc6c011bb78dae81f0bee4eab1d9d429a31e1f2b109b66597130737`.
- OLIVIA final array job: `1368522`.
- Final run root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1368522`.
- Final analysis root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_v3_self_field_final_1368522/final_analysis`.

## Final Classification

Threshold for collapse classification: `1.000e+17` real electrons.

| Case | Classification | N_inst_e_real at threshold row | Mean field fraction | P10 field fraction |
| --- | --- | ---: | ---: | ---: |
| `rate_2.94e13` | `threshold_not_reached` | `1.4251e13` | `0.998719` | `1.00086` |
| `rate_2.94e14` | `threshold_not_reached` | `1.4251e14` | `0.998719` | `1.00086` |
| `rate_2.94e15` | `threshold_not_reached` | `1.4251e15` | `0.998719` | `1.00086` |
| `rate_2.94e16` | `threshold_not_reached` | `1.4251e16` | `0.998719` | `1.00086` |
| `rate_2.94e17` | `no_self_field_collapse_at_1e17` | `1.0155e17` | `0.998719` | `1.00086` |
| `rate_2.94e18` | `no_self_field_collapse_at_1e17` | `1.09293e17` | `0.998719` | `1.00086` |
| `rate_2.94e19` | `no_self_field_collapse_at_1e17` | `1.0125e17` | `0.998719` | `1.00086` |
| `rate_2.94e20` | `no_self_field_collapse_at_1e17` | `1.60069e17` | `0.998719` | `1.00086` |
| `rate_2.94e21` | `no_self_field_collapse_at_1e17` | `4.03968e17` | `0.998719` | `1.00086` |

## Full-History Photon Feedback

The final analyzer requires v3 photon feedback to be nonzero over the full case
history. Some high-rate cases cross `1e17` before photon counters become
nonzero at the threshold row, so the v3 validity check uses the full history
rather than only the first threshold-crossing row.

| Case | Max brems photon weight | Max photon interaction weight | Max photon-seeded electron weight | Max photon-seeded positron weight |
| --- | ---: | ---: | ---: | ---: |
| `rate_2.94e13` | `9.8883372e6` | `3.3362091e7` | `3.3362091e7` | `1.7331594e6` |
| `rate_2.94e14` | `9.8883372e7` | `3.3362091e8` | `3.3362091e8` | `1.7331594e7` |
| `rate_2.94e15` | `9.8883372e8` | `3.3362091e9` | `3.3362091e9` | `1.7331594e8` |
| `rate_2.94e16` | `9.8883372e9` | `3.3362091e10` | `3.3362091e10` | `1.7331594e9` |
| `rate_2.94e17` | `9.8883372e10` | `3.3362091e11` | `3.3362091e11` | `1.7331594e10` |
| `rate_2.94e18` | `9.8883372e11` | `3.3362091e12` | `3.3362091e12` | `1.7331594e11` |
| `rate_2.94e19` | `9.8883372e12` | `3.3362091e13` | `3.3362091e13` | `1.7331594e12` |
| `rate_2.94e20` | `9.9128862e13` | `3.40101846e14` | `3.40101846e14` | `1.669332e13` |
| `rate_2.94e21` | `9.9521646e14` | `3.37155966e15` | `3.37155966e15` | `1.7331594e14` |

## Final-Row Field And Conductivity

| Case | Final N_inst_e_real | Final mean field fraction | Final max sigma |
| --- | ---: | ---: | ---: |
| `rate_2.94e13` | `1.42510100867584e13` | `0.998718835053428` | `1.5120873783492704e-13` |
| `rate_2.94e14` | `1.425101008675835e14` | `0.998718835053428` | `1.5120873783492698e-12` |
| `rate_2.94e15` | `1.4251010086758382e15` | `0.998718835053428` | `1.5120873783492702e-11` |
| `rate_2.94e16` | `1.4251010086758336e16` | `0.998718835053428` | `1.5120873783492695e-10` |
| `rate_2.94e17` | `1.4251010084310166e17` | `0.9987188885024896` | `1.5120873766105114e-09` |
| `rate_2.94e18` | `1.4251010153207875e18` | `0.9987187988776615` | `1.5120873130136375e-08` |
| `rate_2.94e19` | `1.425101158388466e19` | `0.9987180831582183` | `1.5120863481192715e-07` |
| `rate_2.94e20` | `1.4261608627245933e20` | `0.9987111340938494` | `1.4927063188753587e-06` |
| `rate_2.94e21` | `1.4280020480046667e21` | `0.9986453365522353` | `1.5363268319886392e-05` |

## Conclusion

The v3 photon-feedback final array passed the execution and analysis gates. It
shows active RREA multiplication, active brems/photon feedback, photon-seeded
electrons, positrons, low-energy conductivity response, and AMReX/WarpX
Poisson-replacement counters. It does not show self-field collapse at the
`1e17` real-electron threshold. Even the strongest `2.94e21 s^-1` case retained
a final acceleration-zone mean field fraction of about `0.998645`.
