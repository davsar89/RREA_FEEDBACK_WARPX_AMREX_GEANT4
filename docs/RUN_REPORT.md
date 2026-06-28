# RREA Demonstrator Run Report

## Sea-Level Generated Case

- Input deck:
  `cases/inputs_rrea_E1500kVm_6lambda_100keV_3d`
- Field:
  `particles.E_external_particle = 0.0 0.0 -1500000`
- Domain:
  `geometry.prob_lo = -5 -5 0.0`
  `geometry.prob_hi = 5 5 35.78431373`
- Design avalanche length:
  `5.9640522875816995 m`
- Design slab length:
  `35.78431372549019 m = 6.0 design avalanche lengths`
- Seed:
  `10` unit-weight macro-electrons at `100 keV`
- Diagnostics:
  openPMD particle dumps every generated diagnostic interval plus the last
  timestep for collision runs

## Calibrated MCC Table

The final table in `cross_sections/` uses:

```json
{
  "ionization_coefficient_m2": 5e-26,
  "energy_min_eV": 0.0,
  "energy_max_eV": 100000000.0,
  "energy_step_eV": 5000.0
}
```

This is a workflow/calibration table, not a validated electron-air transport
model.

For the 0.25-STP, 1 km altitude run, the case uses a separate effective
ionization table:

```json
{
  "file": "cross_sections/e_air_ionization_rho025_1km_s025.dat",
  "scale_relative_to_sea_level_table": 0.25,
  "ionization_coefficient_m2": 1.25e-26
}
```

This table was selected by bracketing the simplified MCC model so the 1 km
domain produces about six population e-folds while staying below the requested
`10000`-electron ceiling.

## Final Run

Command:

```powershell
conda run -n warpx-rrea powershell -ExecutionPolicy Bypass `
  -File scripts\run_warpx_case.ps1 `
  -InputFile cases\inputs_rrea_E1500kVm_6lambda_100keV_3d `
  -RunRoot runs_final_tuned2 `
  -OmpThreads 4 `
  -MemoryLimitMB 512 `
  -PollSeconds 2
```

Runtime evidence:

- WarpX exit code: `0`
- Watchdog peak working set: `56.9 MB`
- Initial MCC probabilities:
  `non-ionization = 0.001173`, `ionization = 0.004062`
- WarpX warnings:
  none recorded
- Diagnostic size:
  `0.752 MB`

## Analysis Result

Command:

```powershell
conda run -n warpx-rrea python scripts\analyze_openpmd_rrea.py `
  runs_final_tuned2\inputs_rrea_E1500kVm_6lambda_100keV_3d\diags\diag1 `
  --output-dir results\rrea_E1500_6lambda_tuned2
```

Outputs:

- `results/rrea_E1500_6lambda_tuned2/runaway_timeseries.csv`
- `results/rrea_E1500_6lambda_tuned2/avalanche_fit.csv`
- `results/rrea_E1500_6lambda_tuned2/z_histogram_final.csv`
- `results/rrea_E1500_6lambda_tuned2/runaway_timeseries.png`

Key numbers:

```text
N(K > 10 keV): 10 -> 4555
N(K > 100 keV): 0 -> 4550
mean K(K > 10 keV): 5.206 MeV
mean z(K > 10 keV): 27.067 m
max z(K > 10 keV): 35.692 m
fitted lambda: 6.5266 m
slab length / fitted lambda: 5.48
```

## Validation Refresh

Current regenerated validation decks were run in `runs_validation_current/`.

No-collision acceleration check:

```powershell
conda run -n warpx-rrea python scripts\check_no_collision_acceleration.py `
  runs_validation_current\inputs_no_collisions_E0800kVm_6lambda_100keV_3d\diags\diag1 `
  --output results\no_collision_check_current.csv
```

Result:

```text
max absolute uz error: 2.012257e-11
```

No-field collision/range sanity check:

```powershell
conda run -n warpx-rrea python scripts\check_no_field_stopping.py `
  runs_validation_current\inputs_no_field_E0800kVm_6lambda_100keV_3d\diags\diag1 `
  --output-csv results\no_field_stopping_current.csv `
  --summary-json results\no_field_stopping_summary_current.json
```

Result:

```text
initial mean energy: 100.000 keV
last nonempty mean energy: 6.218 keV
mean z advance: 11.501 m
max z reached: 19.552 m
weighted count: 10 -> 7
```

This is a reproducible sanity check for the current effective table, not an
ESTAR-quality stopping-power validation.

## 0.25-STP 1 km Tuned Run

- Input deck:
  `cases/inputs_rrea_rho025_E112p8kVm_1km_tuned6lambda_100keV_3d`
- Field:
  `particles.E_external_particle = 0.0 0.0 -112800`
- Field extent:
  uniform over the whole `z = 0..1000 m` simulation box
- Air density:
  `e_air.background_density = 6.25e+24`
- Domain:
  `geometry.prob_lo = -50 -50 0.0`
  `geometry.prob_hi = 50 50 1000`
- Design avalanche length:
  `166.66666666666669 m`
- Design slab length:
  `1000 m = 6.0 design avalanche lengths`
- Seed:
  `10` unit-weight macro-electrons at `100 keV`
- Diagnostics:
  `diag1.intervals = 80`, with a final dump

Command:

```powershell
conda run -n warpx-rrea powershell -ExecutionPolicy Bypass `
  -File scripts\run_warpx_case.ps1 `
  -InputFile cases\inputs_rrea_rho025_E112p8kVm_1km_tuned6lambda_100keV_3d `
  -RunRoot runs_altitude_tuned_final `
  -OmpThreads 4 `
  -MemoryLimitMB 512 `
  -PollSeconds 2
```

Runtime evidence:

- WarpX exit code: `0`
- Watchdog peak working set: `69.6 MB`
- Initial MCC probabilities:
  `non-ionization = 0.003276`, `ionization = 0.002840`
- WarpX warnings:
  none recorded
- Diagnostic size:
  `17.16 MB`

Analysis command:

```powershell
conda run -n warpx-rrea python scripts\analyze_openpmd_rrea.py `
  runs_altitude_tuned_final\inputs_rrea_rho025_E112p8kVm_1km_tuned6lambda_100keV_3d\diags\diag1 `
  --output-dir results\rrea_rho025_E112p8_1km_tuned6lambda `
  --zmax-m 1000 `
  --domain-length-m 1000 `
  --input-file runs_altitude_tuned_final\inputs_rrea_rho025_E112p8kVm_1km_tuned6lambda_100keV_3d\inputs
```

Outputs:

- `results/rrea_rho025_E112p8_1km_tuned6lambda/electron_population_timeseries.csv`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/population_growth_summary.json`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/electron_population_time.png`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/electron_population_time_z.png`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/electron_population_snapshots_3x3.png`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/electron_population_snapshots_3x3_frames.csv`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/gourbin_comparison_observables.csv`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/gourbin_independent_observables.json`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/warpx_deck_capability_summary.json`
- `results/gourbin_2024/same_setup_certification/current_1km_whole_field.md`
- `results/gourbin_2024/warpx_independent_assessment/assessment.md`
- `results/rrea_rho025_E112p8_1km_tuned6lambda/runaway_timeseries.png`

Key numbers:

```text
weighted N(electrons total): 10 -> 3707
weighted N(K >= 1 MeV): 0 -> 3549
weighted N(K < 1 keV): 0 -> 0
N(K > 10 keV): 10 -> 3707
population multiplier: 370.7
population e-folds: 5.915
equivalent 1 km e-fold length: 169.05 m
mean K(K > 10 keV): 5.441 MeV
mean z(K > 10 keV): 604.520 m
max z(K > 10 keV): 838.988 m
self-quenching evaluable from this deck: no
photon production evaluable from this deck: no
```

## Caveat

This satisfies the Stage A goal: a WarpX run with a constant field,
neutral-background MCC, secondary production, openPMD diagnostics, analysis,
and an avalanche-like exponential fit over a slab sized to about six avalanche
lengths.

Each particle record in the decks is a macro-particle. The Stage A
demonstrators use `w = 1`, so raw macro-particle counts and weighted physical
counts happen to match. Gourbin-scale runs must use larger macro-particle
weights and compare summed weights, not raw record counts.

It does not satisfy a research-grade RREA physics claim. The built-in
`background_mcc` impact ionization model and the smooth effective tables here
must be replaced or benchmarked against validated RREA tools before scientific
use. The decks also keep the field externally imposed (`algo.maxwell_solver =
none`, no particle deposition), so avalanche charge does not self-consistently
screen or collapse the applied field. The independent-assessment report treats
this as a prescribed-field avalanche sanity run, not a same-setup test of the
Gourbin self-quenching effect. The same-setup certification fails this deck on
RZ geometry, 400 kV/m finite acceleration-zone field, the fixed weighted seed
schedule, 1 MeV continuous weighted source, seed macro-particle weight, field
solver/deposition/diagnostics, low-energy density feedback, and photons.
