# Gourbin 2024 N2/O2 Cross-Section Source Path

## Decision

Use a two-source path for the next N2/O2 MCC upgrade:

1. LXCat Itikawa for low-energy molecular momentum-transfer and total
   ionization data.
2. NIST SRD 107 BEB for independent total-ionization comparison and a limited
   bridge through the NIST default 5 keV table range.

The current placeholder split-effective-air tables remain non-science data and
should not be promoted.

## Exact LXCat Processes

The selected LXCat Itikawa process IDs are:

- `2127`: N2 elastic momentum transfer, table 4.
- `2143`: N2 total ionization, threshold `15.58 eV`.
- `2150`: O2 momentum transfer.
- `2146`: O2 total ionization, threshold `12.06 eV`.

These are retrieved by `scripts/fetch_n2_o2_cross_section_sources.py`.

## Caveat For RREA

The selected Itikawa momentum-transfer tables stop at `100 eV`; the selected
Itikawa ionization tables stop near `1 keV`; the default NIST BEB ASCII tables
stop at `5 keV`, and NIST warns that its nonrelativistic BEB web model should
not be used above `10 keV`.

That is useful for the low-energy ionization and swarm side of the feedback
problem, but it is not sufficient by itself for MeV RREA transport. A final
paper-grade run still needs a high-energy treatment, likely using the existing
ESTAR stopping/range path for energy loss and ion-pair bookkeeping, or a
validated relativistic ionization extension.

## Generated Package

Run:

```powershell
python scripts\build_hybrid_n2_o2_cross_sections.py --skip-download
```

Expected output directory:

```text
data/gourbin_2024/hybrid_n2_o2_cross_sections/
```

The implemented package contains the local LXCat/Itikawa files, local NIST BEB
validation files, the local Geant4 `G4EMLOW.8.6.1.tar.gz` archive, extracted
N/O EEDL ionisation files, parsed atomic and molecular CSVs, validation plots,
and final WarpX-format tables under `warpx_tables/`.

The N2/O2 helper now prefers this package when
`warpx_tables/metadata.json` has `science_promotion_allowed: true`.

## Implemented Status

- Geant4 G4EMLOW archive downloaded locally:
  `data/gourbin_2024/hybrid_n2_o2_cross_sections/raw_geant4_g4emlow/G4EMLOW.8.6.1.tar.gz`.
- Extracted Geant4 members:
  `ion-ss-cs-7.dat`, `ion-ss-cs-8.dat`, `ion-sp-7.dat`, `ion-sp-8.dat`.
- Parsed atomic totals:
  `parsed_atomic/e_N_livermore_ionization_total.csv` and
  `parsed_atomic/e_O_livermore_ionization_total.csv`.
- Parsed molecular high-energy approximations:
  `parsed_molecular/e_N2_livermore_atomicx2_ionization.csv` and
  `parsed_molecular/e_O2_livermore_atomicx2_ionization.csv`.
- Final WarpX tables:
  `warpx_tables/e_N2_elastic.dat`,
  `warpx_tables/e_N2_ionization.dat`,
  `warpx_tables/e_O2_elastic.dat`,
  `warpx_tables/e_O2_ionization.dat`.
- Validation passed with `science_promotion_allowed: true`.

The standalone WarpX MCC smoke could not be run in the current shell because
`pywarpx` is not installed in this Python environment.
