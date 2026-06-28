# Gourbin Self-Field Collapse 1e17 Final Report

v3 final analysis status: passed.
Selected table manifest SHA-256: `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21`.

## Decision

No self-field collapse is observed at the 1e17 real-electron threshold in the completed final runs.

## Classification Counts

| Classification | Count |
| --- | ---: |
| `strong_self_field_collapse` | 0 |
| `localized_self_field_collapse` | 0 |
| `partial_self_field_quench` | 0 |
| `no_self_field_collapse_at_1e17` | 5 |
| `threshold_not_reached` | 4 |
| `invalid_run` | 0 |

## Strict Final Gates

| Gate | Status |
| --- | --- |
| Exact selected case set | `passed` |
| One source commit/executable/template/table/slurm family | `passed` |
| No invalid or stale runs | `passed` |

Strict issues:

- `none`

## Cases

| Case | Classification | N_inst_e_real | Selected local metric | Selected field fraction | Global mean field fraction | Manifest SHA |
| --- | --- | ---: | --- | ---: | ---: | --- |
| `rate_2.94e13` | `threshold_not_reached` | `1.0738e+13` | `field_fraction_mean_0_400m_r42m` | `0.997872` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e14` | `threshold_not_reached` | `1.0738e+14` | `field_fraction_mean_0_400m_r42m` | `0.997872` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e15` | `threshold_not_reached` | `1.0738e+15` | `field_fraction_mean_0_400m_r42m` | `0.997872` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e16` | `threshold_not_reached` | `1.0738e+16` | `field_fraction_mean_0_400m_r42m` | `0.997872` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e17` | `no_self_field_collapse_at_1e17` | `1.0738e+17` | `field_fraction_mean_0_400m_r42m` | `0.997872` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e18` | `no_self_field_collapse_at_1e17` | `1.08577e+17` | `field_fraction_mean_0_400m_r42m` | `0.997872` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e19` | `no_self_field_collapse_at_1e17` | `1.08577e+18` | `field_fraction_mean_0_400m_r42m` | `0.997872` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e20` | `no_self_field_collapse_at_1e17` | `1.08577e+19` | `field_fraction_mean_0_400m_r42m` | `0.997871` | `0.998719` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
| `rate_2.94e21` | `no_self_field_collapse_at_1e17` | `1.08575e+20` | `field_fraction_mean_0_400m_r42m` | `0.997856` | `0.998716` | `5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21` |
