# Gourbin RREA MC/PIC v3 Photon Feedback Table Set

This directory contains the checked-in v3 final-candidate table set for native
WarpX/AMReX Gourbin transport with photon feedback enabled.

- `source_data/` contains compact curated dry-air ESTAR/XCOM-style extracts and
  GRRR-style electron-side reference data used to regenerate the MC tables.
- `mc_tables/` contains the interaction tables consumed by
  `GourbinInteractionTables`.
- `manifest.rrea_mc_pic_v3_photon_feedback.json` pins schema 3, photon feedback,
  positron transport, forbidden extrapolation, and SHA256 hashes.
- `inventory.sha256.json` pins the checked-in source and generated artifacts.

Regenerate from the repository root with:

```bash
python gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_grrr_reference_tables.py
python gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_v3_photon_feedback_tables.py
python gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py
```

The v2 no-photon-feedback result remains separate under
`gourbin_rrea_mc_pic_v2_table_set/`.
