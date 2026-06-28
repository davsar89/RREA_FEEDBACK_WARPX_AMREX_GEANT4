# Gourbin RREA MC/PIC v4 full-transport table set

Status: **source-anchored final-candidate, runtime-ready with calibrated v4 profiled-RREA scales**.

This directory imports the reviewed non-Moller v4 source package and combines it
with the accepted corrected hard-Moller tables. It is intentionally additive: it
does not overwrite or invalidate the v2/v3/v3-Moller-corrected table sets.

Primary manifest:

```text
manifest.rrea_mc_pic_v4_full_transport.json
```

Important runtime policy:

- schema 4 full transport runs directly when this manifest validates;
- the hard-Moller MFP uses the current calibrated scale `80.0`;
- electron collision loss uses the current calibrated scale `1.642`, selected
  from the `E0_peak = 90 kV/m` profiled run to give
  `M_peak(E >= 1 MeV) = 2.6637` over `0..5.33 us`;
- final promotion still refuses unless all runtime contracts and process statuses
  are final-ready;
- old proxy CDFs for Compton, pair production, photoelectric secondaries, and
  elastic transport are forbidden.

The generated scalar tables include:

- direct ESTAR electron collision/radiative anchors;
- corrected hard-Moller MFP, secondary CDF, expected loss, calibrated
  profiled-RREA MFP scale, and calibrated profiled-RREA electron
  collision-loss scale;
- restricted electron drag and ion-pair MFP using hard-Moller loss subtraction;
- XCOM component photon rates and charged-feedback channel probabilities;
- Seltzer-Berger/BREMX brems event MFP and photon-energy CDF with rate-yield consistency;
- photoelectric shell/subshell conditional CDF with binding-energy subtraction and local relaxation deposit policy;
- positron annihilation MFP and runtime-model contracts;
- Highland multiple-scattering sanity tables, explicitly not final low-energy transport.

Regenerate offline with:

```bash
python scripts/build_gourbin_v4_full_transport_tables.py
python scripts/validate_gourbin_v4_full_transport_tables.py --seed-ok
```

A strict final-physics validation remains the gate for final claims:

```bash
python scripts/validate_gourbin_v4_full_transport_tables.py --require-final-physics
```
