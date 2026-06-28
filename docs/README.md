# Gourbin 2024 Active Documentation Index

Start here for the current v4 WarpX/AMReX full-transport work.  The repository
now keeps source, reviewed table data, compact evidence, and final reports in
Git; large generated review bundles, patch bundles, local run directories, and
video scratch artifacts are intentionally not tracked.

## Active Evidence And Reports

- `GOURBIN_2024_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.tex` and
  `GOURBIN_2024_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.pdf`: human-readable
  report with comparison figures.
- `GOURBIN_V3_FINAL_PATH_STATUS.md`: historical status of the older v3
  photon-feedback path; useful for audit, not the current active selector.
- `GOURBIN_V3_FINAL_OLIVIA_RUN_RESULT.md`: accepted historical v3 OLIVIA
  final-array record.
- `GOURBIN_V3_SELF_FIELD_COLLAPSE_1E17_FINAL_REPORT.md`: strict nine-case
  self-field collapse decision for the historical v3 campaign.
- `self_field_collapse_1e17_summary.csv` and
  `self_field_collapse_1e17_summary.json`: machine-readable v3 summary.
- `GOURBIN_V3_SELF_FIELD_COLLAPSE_ANALYSIS.json`: strict analyzer output.

## Review Bundles

Line-numbered review bundles are generated on demand instead of checked into
the repository.  Use the generator scripts when a reviewer needs a fresh bundle:

```powershell
python scripts\generate_gourbin_code_bundle.py
python scripts\generate_gourbin_amrex_code_bundle.py
```

Delete generated bundles after review unless they are being committed as a
specific evidence artifact.

## Nonfinal Legacy Material

Historical plans, retired verification reports, local 10 percent
cloud-current searches, early Stage A/reduced-model roadmaps, v2 artifacts, and
pre-hardening final-looking material may live under `legacy_nonfinal/` when
needed for audit.  Old root patch bundles and generated review packages are not
active evidence and should not be restored unless a reviewer explicitly asks for
that historical artifact.
