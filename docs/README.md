# Live documentation

This directory keeps only documentation needed to understand, reproduce, and
operate the current implementation. Git history is the archive for completed
reviews, migration plans, benchmark narratives, and superseded runbooks.

## Canonical documents

- `RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`: current physics/software
  architecture, including its source-defined data-flow diagram.
- `RREA_RERUN_GUIDE.md`: the current local validation and all-physics
  Coleman-Dwyer campaign workflow.
- `OLIVIA_CONNECTION_AND_2FA.md`: the single OLIVIA connection and
  authentication procedure.
- `OLIVIA_COMMAND_WORKFLOW_NOTES.md`: source transfer, Slurm build/run,
  monitoring, quota, and retrieval procedures.

Generated LaTeX files and rendered PDFs are local artifacts, not additional
sources of truth.

## Deliverable output folders (fixed, no exceptions)

- Every "radio" figure PNG lands in `C:\Users\david\Desktop\e125_radio` —
  ALWAYS that folder, never a side folder, never a renamed variant. These
  are really multi-wavelength figures (radio/EFCM panels plus the 337/777 nm
  photometer and ER-2 irradiance panels on one timeline); "radio" is the
  historical name and stays.
- Every rendered video MP4 lands in `C:\Users\david\Desktop\e125_videos`.
- Outdated products are cleaned up or overwritten in place in those folders —
  overwriting old files is fine and preferred over letting them accumulate.
  Mid-run (partial) products carry a `PREFINAL_t<NNN>us` marker in the
  filename; `FINAL` is reserved for completed runs. Location never varies.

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
statistics, feedback contamination, the sub-5-percent bremsstrahlung drag
undercount, the Geant4-anchored (not Geant4) status, and fail-closed
checkpoint/configuration epochs are all specified in `AGENTS.md`. They are not
restated here, so there is one place to change them.

Only caveat not covered there:

- A curl-free radial field taper can create a large fringe field. Production
  taper geometry must pass the driver estimate and the campaign geometry gates.
