#!/usr/bin/env bash
#SBATCH --job-name=rrea_prof_quench
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_quench_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_quench_%j.err

# LAYOUT NOTE (2026-07-04): 16 ranks x 1 thread = measured plateau layout for
# this driver (its amr.max_grid_size stays 128 => 16 boxes => >16 ranks idle;
# OMP threads add nothing). See docs/OLIVIA_MPI_THREAD_SCALING_2026_07.md.

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
WARPX_EXE="${RREA_WARPX_EXE:-${REMOTE_ROOT}/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz}"
PYTHON_BIN="${PYTHON_BIN:-/cluster/projects/nn9526k/dsarria/miniconda3/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_quench_search_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${PROFILED_QUENCH_SCRATCH_OUT:-${SCRATCH_BASE}/profiled_quench_search_${SLURM_JOB_ID:-manual}}"
CALIBRATION_SUMMARY="${PROFILED_E0_CALIBRATION_SUMMARY:-${REMOTE_ROOT}/runs/profiled_e0_six_lambda_search_latest_accepted/profiled_e0_six_lambda_search_summary.json}"
mkdir -p "${OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

stage_profiled_outputs() {
    local status=$?
    mkdir -p "${PERMANENT_OUT}"
    if [[ -d "${OUT}" ]]; then
        rsync -a --prune-empty-dirs \
            --include='*/' \
            --include='*.json' \
            --include='*.csv' \
            --include='*.txt' \
            --include='*.log' \
            --exclude='*' \
            "${OUT}/" "${PERMANENT_OUT}/" || true
    fi
    printf '%s\n' "${OUT}" > "${PERMANENT_OUT}/scratch_output_path.txt"
    printf '%s\n' "${status}" > "${PERMANENT_OUT}/job_exit_status.txt"
    exit "${status}"
}
trap stage_profiled_outputs EXIT

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "PERMANENT_OUT=${PERMANENT_OUT}"
echo "SCRATCH_BASE=${SCRATCH_BASE}"
echo "CALIBRATION_SUMMARY=${CALIBRATION_SUMMARY}"
echo "PROFILED_RUNTIME_SAFETY_FACTOR=${PROFILED_RUNTIME_SAFETY_FACTOR:-1.25}"
echo "PROFILED_OVERSHOOT_M=${PROFILED_OVERSHOOT_M:-100}"
echo "PROFILED_PROPAGATION_SPEED_FRACTION_C=${PROFILED_PROPAGATION_SPEED_FRACTION_C:-0.9}"
echo "PROFILED_ALLOW_UNACCEPTED_CALIBRATION=${PROFILED_ALLOW_UNACCEPTED_CALIBRATION:-0}"
echo "PROFILED_QUENCH_MIN_MULTIPLIER=${PROFILED_QUENCH_MIN_MULTIPLIER:-1.0e-4}"
echo "PROFILED_QUENCH_MAX_MULTIPLIER=${PROFILED_QUENCH_MAX_MULTIPLIER:-4096.0}"
echo "PROFILED_QUENCH_MULTIPLIER_EXPAND_FACTOR=${PROFILED_QUENCH_MULTIPLIER_EXPAND_FACTOR:-2.0}"
echo "PROFILED_INTERACTION_MANIFEST=${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}"
echo "Reminder: run OLIVIA cost before submitting this job."

test -x "${WARPX_EXE}"
test -s EFIELD_profile/digitized_efield_profile.csv
test -s EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
test -s "${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}"

"${PYTHON_BIN}" -m py_compile \
    scripts/rrea_profiled_atmosphere.py \
    scripts/run_rrea_profiled_e0_six_lambda_search.py \
    scripts/run_rrea_profiled_quench_search.py

extra_args=()
if [[ -n "${PROFILED_E0_PEAK_KV_PER_M:-}" ]]; then
    extra_args+=(--e0-peak-kv-per-m "${PROFILED_E0_PEAK_KV_PER_M}")
else
    test -s "${CALIBRATION_SUMMARY}"
    extra_args+=(--calibration-summary "${CALIBRATION_SUMMARY}")
fi
if [[ "${PROFILED_ALLOW_UNACCEPTED_CALIBRATION:-0}" == "1" ]]; then
    extra_args+=(--allow-unaccepted-calibration)
fi

"${PYTHON_BIN}" scripts/run_rrea_profiled_quench_search.py \
    --warpx-exe "${WARPX_EXE}" \
    --output-dir "${OUT}" \
    --manifest "${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}" \
    --launcher srun \
    --ranks "${SLURM_NTASKS:-4}" \
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}" \
    --bisect-iterations "${QUENCH_BISECT_ITERATIONS:-6}" \
    --min-multiplier "${PROFILED_QUENCH_MIN_MULTIPLIER:-1.0e-4}" \
    --max-multiplier "${PROFILED_QUENCH_MAX_MULTIPLIER:-4096.0}" \
    --multiplier-expand-factor "${PROFILED_QUENCH_MULTIPLIER_EXPAND_FACTOR:-2.0}" \
    --macro-count "${PROFILED_QUENCH_MACRO_COUNT:-1000}" \
    --base-injected-real-electrons "${PROFILED_QUENCH_BASE_INJECTED_REAL_ELECTRONS:-1.0e7}" \
    --diag-interval "${PROFILED_QUENCH_DIAG_INTERVAL:-10}" \
    --runtime-safety-factor "${PROFILED_RUNTIME_SAFETY_FACTOR:-1.25}" \
    --overshoot-m "${PROFILED_OVERSHOOT_M:-100}" \
    --propagation-speed-fraction-c "${PROFILED_PROPAGATION_SPEED_FRACTION_C:-0.9}" \
    "${extra_args[@]}"

test -s "${OUT}/profiled_quench_search_summary.json"
rsync -a --prune-empty-dirs \
    --include='*/' \
    --include='*.json' \
    --include='*.csv' \
    --include='*.txt' \
    --include='*.log' \
    --exclude='*' \
    "${OUT}/" "${PERMANENT_OUT}/"
ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_quench_search_latest"
cat "${PERMANENT_OUT}/profiled_quench_search_summary.json"
date
echo "profiled quench search scratch output: ${OUT}"
echo "profiled quench search staged evidence: ${PERMANENT_OUT}"
