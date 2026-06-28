# Gourbin Self-Field Collapse 1e17 Final Report

Final analysis status: passed.

## Decision

No self-field collapse is observed at the 1e17 real-electron threshold in the completed final runs.

## Provenance

- Simulation source commit: `0c5c86a`.
- Build-smoke Slurm job: `1365241`.
- Final nine-case Slurm array job: `1365285`.
- V2 manifest SHA256:
  `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d`.
- Photon feedback: `disabled`.
- Remote run root:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_self_field_final_1365285`.
- Local summary artifacts:
  `docs/self_field_collapse_1e17_summary.csv` and
  `docs/self_field_collapse_1e17_summary.json`.

## Classification Counts

| Classification | Count |
| --- | ---: |
| `strong_self_field_collapse` | 0 |
| `localized_self_field_collapse` | 0 |
| `partial_self_field_quench` | 0 |
| `no_self_field_collapse_at_1e17` | 5 |
| `threshold_not_reached` | 4 |
| `invalid_run` | 0 |

## Cases

| Case | Classification | N_inst_e_real | Mean field fraction | P10 field fraction | Manifest SHA |
| --- | --- | ---: | ---: | ---: | --- |
| `rate_2.94e13` | `threshold_not_reached` | `4.41849e+13` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e14` | `threshold_not_reached` | `4.41849e+14` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e15` | `threshold_not_reached` | `4.41849e+15` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e16` | `threshold_not_reached` | `4.41849e+16` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e17` | `no_self_field_collapse_at_1e17` | `1.04966e+17` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e18` | `no_self_field_collapse_at_1e17` | `1.10983e+17` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e19` | `no_self_field_collapse_at_1e17` | `1.3363e+17` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e20` | `no_self_field_collapse_at_1e17` | `1.96511e+17` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |
| `rate_2.94e21` | `no_self_field_collapse_at_1e17` | `4.98229e+17` | `0.998719` | `1.00086` | `9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d` |

## Interpretation

The five highest-rate cases crossed `N_inst_e_real >= 1.0e17`, but the
acceleration-zone mean field fraction remained approximately `0.9987` at the
threshold rows and the 10th-percentile field fraction remained above `1.0004`.
That is classified as `no_self_field_collapse_at_1e17`.

The repeated `0.75` minimum field fraction is already present in low-rate and
no-threshold cases, so it is treated as a localized field-metric/boundary or
stencil-level feature rather than a collapse signature. It occupies less than
10% of the acceleration-region volume, and the below-half-field volume remains
zero.

The electric field did change in the self-consistent solve. In the strongest
`2.94e21 s^-1` case at the final step, `N_inst_e_real` reached
`4.409587127349745e21`, `max_sigma` reached `3.4516220244226194e-04`, and the
minimum acceleration-zone field fraction dropped to `0.6803623334864601`.
However, the acceleration-zone mean field fraction was still
`0.9985855376241828`, and the fraction of acceleration-zone volume below
half-field was `0.0`. This is a local field perturbation, not a collapse.
