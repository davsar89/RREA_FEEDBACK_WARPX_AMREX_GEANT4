#!/usr/bin/env bash
#SBATCH --job-name=gourbin_10pct_quench
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_10pct_quench_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_10pct_quench_%j.err

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load CMake/3.31.3-GCCcore-14.2.0 Ninja/1.12.1-GCCcore-14.2.0 git/2.49.0-GCCcore-14.2.0

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
WARPX_EXE="${GOURBIN_WARPX_EXE:-${REMOTE_ROOT}/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz}"
PYTHON_BIN="${PYTHON_BIN:-${REMOTE_ROOT}/containers/warpx-conda/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

OUT="${REMOTE_ROOT}/runs/local_10pct_quench_search_${SLURM_JOB_ID}"
RUN_RATE_SEARCH="${RUN_RATE_SEARCH:-1}"
RATE_MULTIPLIERS=(${RATE_MULTIPLIERS:-1 2 4 8 16})
DENSITY_BISECT_ITERATIONS="${DENSITY_BISECT_ITERATIONS:-12}"
RATE_BISECT_ITERATIONS="${RATE_BISECT_ITERATIONS:-4}"
RATE_MAX_STEP="${RATE_MAX_STEP:-668}"
RATE_STOP_TIME_S="${RATE_STOP_TIME_S:-1.67e-6}"
RATE_DIAG_INTERVAL="${RATE_DIAG_INTERVAL:-10}"

mkdir -p "${OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "RUN_RATE_SEARCH=${RUN_RATE_SEARCH}"
echo "RATE_MULTIPLIERS=${RATE_MULTIPLIERS[*]}"
echo "Reminder: read OLIVIA docs, copy git archive HEAD, and run cost before submitting."

test -x "${WARPX_EXE}"
test -s "${REPO_ROOT}/scripts/run_gourbin_10pct_local_quench_search.py"
test -s "${REPO_ROOT}/cases/gourbin_2024/amrex_smoke/gourbin_local_quench/inputs"
test -s "${REPO_ROOT}/cases/gourbin_2024/amrex_final_templates_v3_photon_feedback/rate_2.94e21/inputs"
test -s "${REPO_ROOT}/cases/gourbin_2024/seed_schedules/rate_2.94e21_seed_schedule.csv"

"${PYTHON_BIN}" -m py_compile \
    "${REPO_ROOT}/scripts/run_gourbin_10pct_local_quench_search.py"

args=(
    "${REPO_ROOT}/scripts/run_gourbin_10pct_local_quench_search.py"
    --warpx-exe "${WARPX_EXE}"
    --launcher srun
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}"
    --ranks "${SLURM_NTASKS:-4}"
    --output-dir "${OUT}"
    --density-bisect-iterations "${DENSITY_BISECT_ITERATIONS}"
    --rate-bisect-iterations "${RATE_BISECT_ITERATIONS}"
    --rate-max-step "${RATE_MAX_STEP}"
    --rate-stop-time-s "${RATE_STOP_TIME_S}"
    --rate-diag-interval "${RATE_DIAG_INTERVAL}"
)

if [[ "${RUN_RATE_SEARCH}" == "1" ]]; then
    args+=(--run-rate-search)
fi
for multiplier in "${RATE_MULTIPLIERS[@]}"; do
    args+=(--rate-multiplier "${multiplier}")
done

"${PYTHON_BIN}" "${args[@]}"

test -s "${OUT}/local_10pct_quench_search_summary.json"
cat "${OUT}/local_10pct_quench_search_summary.json"

date
echo "local 10pct quench search output: ${OUT}"
