# Profiled Direction Audit Result

Date: 2026-06-26

Source commits:

- `19e31ca`: added direction-audit diagnostics, low-weight tracer video mode, seed timing controls, and transverse-kick direction sampling.
- `c4316af`: clamped conditional CDF sampling to table bounds, avoiding an abort when a transported particle exceeded the highest tabulated primary-energy group.

OLIVIA jobs:

- Build-smoke `1374489`: passed, `COMPLETED 0:0`, peak batch RSS about `12.2 GB`.
- First direction audit `1374526`: failed during low-weight transport because `Gourbin conditional CDF primary energy out of range` aborted near `0.9975 us`.
- Build-smoke `1374612`: passed after the CDF clamp, `COMPLETED 0:0`, peak batch RSS about `12.2 GB`.
- Direction audit rerun `1374616`: passed, `COMPLETED 0:0`, staged compact CSV/JSON evidence under `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_direction_audit_1374616`.

Quota/disk checks before submission:

- `cost` showed about `31,066.76` billing hours available before the second build/audit.
- Plain `dusage` failed due a login-node Python module issue, so fallback checks were used: project directory about `37 GB`, about `210k` files.

## Main Conclusion

The profiled code transports low-weight upward seeds vertically. The radial-looking earlier movie is not evidence that the seed momentum or electric-field direction is wrong. It is consistent with a high-weight impulsive charge packet producing a strong radial self-field.

## Low-Weight Ballistic Audit

Configuration:

- `macro_count = 10000`
- `injected_real_electrons = 10000`
- cloud-current closure disabled
- transport disabled with `gourbin.debug_disable_transport=1`
- profiled field/density at `E0 = 81 kV/m`

At `1.10 us`:

- energetic macro count: `10000`
- energetic real weight: `10000`
- mean `z`: `3366.14 m`
- mean `r`: `27.9999 m`
- mean `uz/u`: `0.999999999999997`
- fraction `uz > 0`: `1.0`
- mean `|u_r|/|u_z|`: `2.03e-7`
- max active-band `|Er|/|Ez|`: `2.92e-6`
- active-band field stayed fixed: max `|E| / E0 = 0.99948`

Interpretation: with low charge and no transport scattering, the particles move upward and retain nearly zero radial momentum.

## Low-Weight Transport Audit

Configuration:

- `macro_count = 10000`
- `injected_real_electrons = 10000`
- cloud-current closure disabled
- full corrected Moller/photon-feedback transport enabled
- profiled field/density at `E0 = 81 kV/m`

At `1.10 us`:

- energetic macro count: `927671`
- energetic real weight: `927671`
- mean `z`: `3335.93 m`
- mean `r`: `40.61 m`
- max `r`: `145.88 m`
- mean `uz/u`: `0.999576`
- fraction `uz > 0`: `1.0`
- mean `|u_r|/|u_z|`: `0.0168`
- mean `|Er|/|Ez|`: `1.59e-6`
- max `|Er|/|Ez|`: `2.92e-6`

Interpretation: transport scattering broadens the radius, but the energetic population remains overwhelmingly upward. The field has no meaningful radial self-field in the low-weight case.

## High-Weight Short Audit

Configuration:

- `macro_count = 10000`
- `injected_real_electrons = 6.042963902381328e16`
- cloud-current closure enabled
- profiled field/density at `E0 = 81 kV/m`

Self-field estimates from the injected charge:

- injected charge magnitude: `0.0096819 C`
- rough uniform-sphere self-field: `98.66 kV/m`
- rough uniform-cylinder self-field: `147.99 kV/m`

At `1.10 us`:

- energetic macro count: `6460`
- energetic real weight: `3.903754680938156e16`
- mean `z`: `3352.75 m`
- mean `r`: `78.995 m`
- max `r`: `146.47 m`
- mean `uz/u`: `0.999212`
- fraction `uz > 0`: `1.0`
- mean `|u_r|/|u_z|`: `0.0248`
- mean `|Er|`: `7.64 kV/m`
- max `|Er|`: `75.30 kV/m`
- mean `|Er|/|Ez|`: `0.0928`
- max `|Er|/|Ez|`: `1.254`
- max `|E| / E0`: `1.549`

Interpretation: the high-weight packet generates a radial electric field comparable to the background vertical field. That explains the radial-looking high-weight movie and should be labeled as charge-feedback behavior, not clean tracer transport.

## Next Video Rule

Do not treat a high-weight quench movie as a clean transport visualization. Produce two separate video products:

1. Low-weight tracer or low-weight transport movie: demonstrates upward RREA transport with negligible self-field.
2. High-weight quench movie: demonstrates charge-feedback and radial self-field behavior.

Keep staged outputs compact: MP4/PNG previews, CSV/JSON summaries, and logs only. Do not copy raw frame dumps or large run directories back from OLIVIA.
