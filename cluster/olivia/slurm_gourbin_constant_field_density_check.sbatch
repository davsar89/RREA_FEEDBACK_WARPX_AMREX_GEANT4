#!/usr/bin/env bash
#SBATCH --job-name=gourbin_const_e0
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_const_e0_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_const_e0_%j.err

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
WARPX_EXE="${GOURBIN_WARPX_EXE:-${REMOTE_ROOT}/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz}"
PYTHON_BIN="${PYTHON_BIN:-${REMOTE_ROOT}/containers/warpx-conda/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

PERMANENT_OUT="${REMOTE_ROOT}/runs/constant_field_density_check_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${CONSTANT_E0_SCRATCH_OUT:-${SCRATCH_BASE}/constant_field_density_check_${SLURM_JOB_ID:-manual}}"
mkdir -p "${OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

stage_constant_outputs() {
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
trap stage_constant_outputs EXIT

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "PERMANENT_OUT=${PERMANENT_OUT}"
echo "SCRATCH_BASE=${SCRATCH_BASE}"
echo "CONSTANT_E0_VALUES_KVPM=${CONSTANT_E0_VALUES_KVPM:-150 175 200 225}"
echo "CONSTANT_DENSITY_RATIO=${CONSTANT_DENSITY_RATIO:-0.25}"
echo "CONSTANT_SEED_ENERGY_EV=${CONSTANT_SEED_ENERGY_EV:-1.0e6}"
echo "CONSTANT_MACRO_COUNT=${CONSTANT_MACRO_COUNT:-10000}"
echo "CONSTANT_INJECTED_REAL_ELECTRONS=${CONSTANT_INJECTED_REAL_ELECTRONS:-10000}"
echo "CONSTANT_INTERACTION_MANIFEST=${CONSTANT_INTERACTION_MANIFEST:-gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json}"
echo "Reminder: run OLIVIA cost and dusage before submitting this job."

test -x "${WARPX_EXE}"
test -s cases/gourbin_2024/amrex_final_templates/rate_2.94e13/inputs
test -s "${CONSTANT_INTERACTION_MANIFEST:-gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json}"

"${PYTHON_BIN}" -m py_compile \
    scripts/gourbin_profiled_atmosphere.py \
    scripts/run_gourbin_constant_field_density_check.py

extra_args=()
read -r -a e0_values <<< "${CONSTANT_E0_VALUES_KVPM:-150 175 200 225}"
for e0_value in "${e0_values[@]}"; do
    extra_args+=(--e0-kv-per-m "${e0_value}")
done

"${PYTHON_BIN}" scripts/run_gourbin_constant_field_density_check.py \
    --warpx-exe "${WARPX_EXE}" \
    --output-dir "${OUT}" \
    --manifest "${CONSTANT_INTERACTION_MANIFEST:-gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json}" \
    --launcher srun \
    --ranks "${SLURM_NTASKS:-4}" \
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}" \
    --density-ratio "${CONSTANT_DENSITY_RATIO:-0.25}" \
    --seed-energy-eV "${CONSTANT_SEED_ENERGY_EV:-1.0e6}" \
    --macro-count "${CONSTANT_MACRO_COUNT:-10000}" \
    --injected-real-electrons "${CONSTANT_INJECTED_REAL_ELECTRONS:-10000}" \
    --diag-interval "${CONSTANT_DIAG_INTERVAL:-20}" \
    --max-step "${CONSTANT_MAX_STEP:-668}" \
    --stop-time-s "${CONSTANT_STOP_TIME_S:-1.67e-6}" \
    "${extra_args[@]}"

test -s "${OUT}/constant_field_density_check_summary.json"
rsync -a --prune-empty-dirs \
    --include='*/' \
    --include='*.json' \
    --include='*.csv' \
    --include='*.txt' \
    --include='*.log' \
    --exclude='*' \
    "${OUT}/" "${PERMANENT_OUT}/"
ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/constant_field_density_check_latest"
cat "${PERMANENT_OUT}/constant_field_density_check_summary.json"
date
echo "constant field density scratch output: ${OUT}"
echo "constant field density staged evidence: ${PERMANENT_OUT}"
