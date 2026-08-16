# Live documentation

This directory keeps only documentation needed to understand, reproduce, and
operate the current implementation. Git history is the archive for completed
reviews, migration plans, benchmark narratives, and superseded runbooks.

## Canonical documents

- `RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`: current physics/software
  architecture, including its source-defined data-flow diagram.
- `rrea_pic_explainer.tex`: narrative explainer of how RREA with feedback is
  simulated in the RZ particle-in-cell code and how the radio and optical
  signals are extracted from it. Shares the architecture guide's colour
  grammar; it explains, it does not define — the guide stays authoritative.
- `RREA_RERUN_GUIDE.md`: the current local validation, restart contract,
  OLIVIA capture submission, and all-physics Coleman-Dwyer campaign
  workflow.
- `OLIVIA_CONNECTION_AND_2FA.md`: the single OLIVIA connection and
  authentication procedure.
- `OLIVIA_COMMAND_WORKFLOW_NOTES.md`: source transfer, Slurm build/run,
  monitoring, quota, retrieval, and the ordered capture-to-deliverable
  procedure (reduce on the host, render, pull, draw).

Generated LaTeX files and rendered PDFs are local artifacts, not additional
sources of truth.

## Literature

`docs/papers/` holds the cited source papers and is the only place they live.
It is tracked (private remote), via a `!docs/papers/` exception to the blanket
`*.pdf` ignore, and `*.pdf binary` in `.gitattributes` keeps the bytes exact.
Compiled PDFs of the `.tex` documents above stay untracked: they are build
products, not sources. When code or a doc cites a paper, cite the repo path.

## Deliverable output folders

Two folders, both in the repo root and both gitignored (products, not sources):
`e125_radio` for figure PNGs and their companion CSVs, `e125_videos` for the
MP4s. They moved here from the Desktop on 2026-08-15; captures now run locally,
so keeping products beside the repo that made them beats a path outside it.

The rules that govern what goes in them -- overwrite in place, FINAL naming,
one file per video, the frozen figure layout -- are policy in `AGENTS.md`,
"Deliverable outputs".

## External dependency: cloudscat

The optical figures transport 337.1/777.4 nm light from the source to the
observer through the thundercloud with **cloudscat** (ALOFT campaign Monte
Carlo radiative transfer; Luque et al., Geosci. Model Dev. 13, 5549, 2020).
`scripts/rrea_cloud_scattering.py` owns the upstream URL, the pinned SHA, and
the clone/build policy (`AGENTS.md`, "Local builds and checks"): it builds the
dependency on first use and, if the clone is missing or its SHA has moved,
fails closed printing the exact clone and build commands to run.

The binary is built under WSL because the upstream README warns that MinGW
`-march=native` crashes multithreaded runs. Runs are cached by config hash under
`tmp/cloudscat_runs/`, so a case is transported once however often the
figures are redrawn; budget a few minutes per band for the first run.
Verify the coupling with `python scripts/rrea_cloud_scattering.py`, whose
closed-form check reproduces `sum(Q)/(4 pi d^2)` to machine precision.

## Active physics and interpretation caveats

The frozen transport package, the exactly-1.0 physical scales, the all-physics
10 us Coleman-Dwyer contract and its label, the cumulative signed
local-runaway plane-flux observable, the shared 276/284 interval, realization
statistics, feedback contamination, the manifest-owned tracked-bremsstrahlung cut and its
undercount caveat, the Geant4-anchored (not Geant4) status, and fail-closed
checkpoint/configuration epochs are all specified in `AGENTS.md`. They are not
restated here, so there is one place to change them.

Only caveat not covered there:

- A curl-free radial field taper can create a large fringe field. Production
  taper geometry must pass the driver estimate and the campaign geometry gates.
