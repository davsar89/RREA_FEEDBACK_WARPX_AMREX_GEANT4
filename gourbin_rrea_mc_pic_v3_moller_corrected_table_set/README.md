# Gourbin v3 Moller-Corrected Photon-Feedback Tables

This table set preserves the v3 photon-feedback transport tables and replaces
the ad hoc hard-Moller knock-on branch with an integrated free-electron Moller
delta-ray production model.  The default hard-secondary threshold is 100 keV.

The table set is intentionally separate from
`gourbin_rrea_mc_pic_v3_photon_feedback_table_set/` so old v3 evidence remains
reproducible.

Key policy:

- `gourbin.low_energy_cutoff_eV = 1000` remains the mesh-fluid deposition cutoff.
- `gourbin.hard_moller_secondary_threshold_eV = 100000` is the explicit
  knock-on production cutoff.
- Mean free paths are written at STP and scale as `mfp_STP / density_ratio`.
- Continuous collision loss should be restricted by subtracting explicit
  hard-Moller energy loss above the cutoff.
