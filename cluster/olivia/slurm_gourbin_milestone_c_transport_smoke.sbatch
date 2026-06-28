#!/usr/bin/env bash
#SBATCH --job-name=gourbin_c_transport
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_c_transport_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_c_transport_%j.err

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

OUT="${REMOTE_ROOT}/runs/milestone_c_transport_smoke_${SLURM_JOB_ID}"
mkdir -p "${OUT}" "${REMOTE_ROOT}/logs"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "Reminder: read OLIVIA docs, copy local code, and run cost before submitting this Slurm job."

test -x "${WARPX_EXE}"
test -s "${REPO_ROOT}/scripts/run_gourbin_milestone_c_transport_smoke.py"

"${PYTHON_BIN}" -m py_compile \
    "${REPO_ROOT}/scripts/run_gourbin_milestone_c_transport_smoke.py" \
    "${REPO_ROOT}/scripts/validate_gourbin_milestone_c_transport.py"

"${PYTHON_BIN}" "${REPO_ROOT}/scripts/validate_gourbin_milestone_c_transport.py"

"${PYTHON_BIN}" "${REPO_ROOT}/scripts/run_gourbin_milestone_c_transport_smoke.py" \
    --warpx-exe "${WARPX_EXE}" \
    --launcher srun \
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}" \
    --ranks 4 \
    --output-dir "${OUT}"

test -s "${OUT}/milestone_c_transport_smoke_summary.json"
cat "${OUT}/milestone_c_transport_smoke_summary.json"

date
echo "Milestone C transport smoke output: ${OUT}"
