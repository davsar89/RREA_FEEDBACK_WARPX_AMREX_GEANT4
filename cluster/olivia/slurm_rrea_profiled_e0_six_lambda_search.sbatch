#!/usr/bin/env bash
#SBATCH --job-name=rrea_prof_e0
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_e0_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_e0_%j.err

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

PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_e0_six_lambda_search_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${PROFILED_E0_SCRATCH_OUT:-${SCRATCH_BASE}/profiled_e0_six_lambda_search_${SLURM_JOB_ID:-manual}}"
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
echo "PROFILED_E0_VALUES=${PROFILED_E0_VALUES:-60 70 80 85 90 95 100 105 110 115 120 125 130 140 150 160}"
echo "PROFILED_E0_SEED_ENERGY_EV_VALUES=${PROFILED_E0_SEED_ENERGY_EV_VALUES:-1.0e6}"
echo "PROFILED_RUNTIME_SAFETY_FACTOR=${PROFILED_RUNTIME_SAFETY_FACTOR:-1.25}"
echo "PROFILED_OVERSHOOT_M=${PROFILED_OVERSHOOT_M:-100}"
echo "PROFILED_PROPAGATION_SPEED_FRACTION_C=${PROFILED_PROPAGATION_SPEED_FRACTION_C:-0.9}"
echo "PROFILED_MAX_PREDICTED_AVALANCHE_LENGTHS=${PROFILED_MAX_PREDICTED_AVALANCHE_LENGTHS:-8.5}"
echo "PROFILED_AUTO_EXPAND_E0=${PROFILED_AUTO_EXPAND_E0:-0}"
echo "PROFILED_E0_MAX_KV_PER_M=${PROFILED_E0_MAX_KV_PER_M:-160}"
echo "PROFILED_E0_EXPAND_FACTOR=${PROFILED_E0_EXPAND_FACTOR:-1.25}"
echo "PROFILED_INTERACTION_MANIFEST=${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}"
echo "Reminder: run OLIVIA cost before submitting this job."

test -x "${WARPX_EXE}"
test -s EFIELD_profile/digitized_efield_profile.csv
test -s EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
test -s "${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}"

"${PYTHON_BIN}" -m py_compile \
    scripts/rrea_profiled_atmosphere.py \
    scripts/run_rrea_profiled_e0_six_lambda_search.py

extra_args=()
read -r -a e0_values <<< "${PROFILED_E0_VALUES:-60 70 80 85 90 95 100 105 110 115 120 125 130 140 150 160}"
for e0_value in "${e0_values[@]}"; do
    extra_args+=(--e0-kv-per-m "${e0_value}")
done
read -r -a seed_energy_values <<< "${PROFILED_E0_SEED_ENERGY_EV_VALUES:-1.0e6}"
for seed_energy_value in "${seed_energy_values[@]}"; do
    extra_args+=(--seed-energy-eV "${seed_energy_value}")
done
if [[ "${PROFILED_ALLOW_HOT_CANDIDATES:-0}" == "1" ]]; then
    extra_args+=(--allow-hot-candidates)
fi
if [[ "${PROFILED_AUTO_EXPAND_E0:-0}" == "1" ]]; then
    extra_args+=(--auto-expand-e0)
fi

"${PYTHON_BIN}" scripts/run_rrea_profiled_e0_six_lambda_search.py \
    --warpx-exe "${WARPX_EXE}" \
    --output-dir "${OUT}" \
    --manifest "${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}" \
    --launcher srun \
    --ranks "${SLURM_NTASKS:-4}" \
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}" \
    --bisect-iterations "${E0_BISECT_ITERATIONS:-4}" \
    --macro-count "${PROFILED_E0_MACRO_COUNT:-1000}" \
    --injected-real-electrons "${PROFILED_E0_INJECTED_REAL_ELECTRONS:-1.0e7}" \
    --diag-interval "${PROFILED_E0_DIAG_INTERVAL:-20}" \
    --runtime-safety-factor "${PROFILED_RUNTIME_SAFETY_FACTOR:-1.25}" \
    --overshoot-m "${PROFILED_OVERSHOOT_M:-100}" \
    --propagation-speed-fraction-c "${PROFILED_PROPAGATION_SPEED_FRACTION_C:-0.9}" \
    --max-e0-kv-per-m "${PROFILED_E0_MAX_KV_PER_M:-160}" \
    --e0-expand-factor "${PROFILED_E0_EXPAND_FACTOR:-1.25}" \
    --max-predicted-avalanche-lengths "${PROFILED_MAX_PREDICTED_AVALANCHE_LENGTHS:-8.5}" \
    "${extra_args[@]}"

test -s "${OUT}/profiled_e0_six_lambda_search_summary.json"
rsync -a --prune-empty-dirs \
    --include='*/' \
    --include='*.json' \
    --include='*.csv' \
    --include='*.txt' \
    --include='*.log' \
    --exclude='*' \
    "${OUT}/" "${PERMANENT_OUT}/"
ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_e0_six_lambda_search_latest"
STATUS=$("${PYTHON_BIN}" - <<PY_STATUS
import json
from pathlib import Path
summary = json.loads(Path("${PERMANENT_OUT}/profiled_e0_six_lambda_search_summary.json").read_text(encoding="utf-8"))
print(summary.get("status", ""))
PY_STATUS
)
if [[ "${STATUS}" == "passed" ]]; then
    ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_e0_six_lambda_search_latest_accepted"
else
    echo "Profiled E0 search did not reach accepted six-lambda multiplication; status=${STATUS}" >&2
fi
cat "${PERMANENT_OUT}/profiled_e0_six_lambda_search_summary.json"
date
echo "profiled E0 search scratch output: ${OUT}"
echo "profiled E0 search staged evidence: ${PERMANENT_OUT}"
