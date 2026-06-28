# Gourbin 2024 End-to-End Cluster Runbook

This runbook is the active workflow after the cleanup patch.  It replaces the
previous maze of rehearsal and refusal artifacts with one end-to-end command
that produces the fixed-paper-setup evaluation outputs and final plots.

## What the run does

The pipeline performs these steps in order:

1. Regenerates the Gourbin 2024 case matrix if it is missing.
2. Regenerates the deterministic weighted seed schedules if the per-rate CSV
   schedules are missing.
3. Runs the paper-geometry self-consistent RZ evaluation scan for all nine
   injection rates from `2.94e13` to `2.94e21 s^-1`.
4. Writes per-rate time series, density profiles, field profiles, final-field
   arrays, summaries, and field-collapse metrics.
5. Makes final plots and a final report from the just-generated outputs.
6. When requested by the Slurm defaults, runs guarded PyWarpX native high/low
   feedback pilots plus a short N2/O2 MCC smoke.  These native pilots are
   evidence that the WarpX particle/grid/field path still runs; the final
   scientific classification is generated from the self-consistent RZ scan.

## Submit on Slurm

From the repository root on the cluster:

```bash
mkdir -p runs_gourbin_2024/slurm results/gourbin_2024
sbatch scripts/slurm_gourbin_2024_end_to_end.sbatch
```

The Slurm wrapper uses 1 node, 128 CPU cores, 400 GiB RAM, and a 3-day walltime
request by default.  It writes the main pipeline output to
`results/gourbin_2024/final_evaluation_$SLURM_JOB_ID` and native pilot output to
`runs_gourbin_2024/native_feedback_final_pilots_$SLURM_JOB_ID`.

To run the final evaluator without native PyWarpX pilots, submit:

```bash
RUN_NATIVE_PILOTS=0 RUN_NATIVE_N2O2_SMOKE=0 \
  sbatch scripts/slurm_gourbin_2024_end_to_end.sbatch
```

To force the reference-table physics path and fail if the reference CSV tables
are missing, submit:

```bash
PHYSICS_FIDELITY=reference sbatch scripts/slurm_gourbin_2024_end_to_end.sbatch
```

## Run directly in an existing allocation

```bash
python scripts/gourbin_2024_end_to_end.py \
  --output-dir results/gourbin_2024/final_evaluation_manual \
  --native-output-dir runs_gourbin_2024/native_feedback_final_pilots_manual \
  --physics-fidelity auto \
  --run-native-pilots \
  --run-native-n2o2-smoke
```

The reduced scan can also be run alone:

```bash
python scripts/generate_gourbin_case_matrix.py
python scripts/generate_gourbin_seed_schedules.py
python scripts/gourbin_reduced_rz_model.py \
  --output-dir results/gourbin_2024/self_consistent_rz_scan_manual \
  --seed-schedule-manifest cases/gourbin_2024/seed_schedules/seed_schedule_manifest.json \
  --seed-sampling-mode stratified \
  --transport-sampling-mode stratified \
  --particle-grid-coupling linear \
  --merge-strategy systematic_resample \
  --max-active-electron-mps 10000 \
  --max-active-photon-mps 10000 \
  --snapshot-rate 2.94e21 \
  --snapshot-count 9
python scripts/gourbin_2024_make_final_plots.py \
  results/gourbin_2024/self_consistent_rz_scan_manual \
  --output-dir results/gourbin_2024/self_consistent_rz_scan_manual/final_plots
```

## Outputs to inspect

For an end-to-end run, inspect:

```text
results/gourbin_2024/final_evaluation_<jobid>/pipeline_manifest.json
results/gourbin_2024/final_evaluation_<jobid>/pipeline.log
results/gourbin_2024/final_evaluation_<jobid>/self_consistent_rz_scan/scan_summary.csv
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_classification.json
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_evaluation_report.md
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_figure1_density_slice.png
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_figure2_density_profiles.png
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_figure3_electrons_time_series.png
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_figure3_photons_time_series.png
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_figure4_final_counts.png
results/gourbin_2024/final_evaluation_<jobid>/final_plots/final_field_collapse_time_series.png
```

Per-rate outputs are under:

```text
results/gourbin_2024/final_evaluation_<jobid>/self_consistent_rz_scan/rate_*/
```

Each per-rate directory contains `time_series.csv`, `density_profile.csv`,
`field_profile.csv`, `summary.json`, `field_collapse_metrics.json`, and the
low-energy/field arrays needed for independent inspection.

## Classification rule used by the final report

The report classifies the result as `same_effect_emerges` only when the high-rate
cases show a plateau relative to the two-order-of-magnitude injection-rate span,
the acceleration-zone field collapses, and the maximum low-energy density enters
the expected saturation scale.  Otherwise it records `partial_effect_emerges` or
`effect_absent_or_not_resolved` and leaves the numerical outputs intact for
inspection.
