#!/usr/bin/env bash
#SBATCH --job-name=rrea_local_quench
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_local_quench_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_local_quench_%j.err

# LAYOUT NOTE (2026-07-04): 16 ranks x 1 thread = measured plateau layout for
# this driver (its amr.max_grid_size stays 128 => 16 boxes => >16 ranks idle;
# OMP threads add nothing). See docs/OLIVIA_MPI_THREAD_SCALING_2026_07.md.

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load CMake/3.31.3-GCCcore-14.2.0 Ninja/1.12.1-GCCcore-14.2.0 git/2.49.0-GCCcore-14.2.0

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
WARPX_EXE="${RREA_WARPX_EXE:-${REMOTE_ROOT}/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz}"
PYTHON_BIN="${PYTHON_BIN:-/cluster/projects/nn9526k/dsarria/miniconda3/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

OUT="${REMOTE_ROOT}/runs/local_field_quench_validation_${SLURM_JOB_ID}"
mkdir -p "${OUT}" "${REMOTE_ROOT}/logs"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "Reminder: read OLIVIA docs, copy local code with git archive, and run cost before submitting."

test -x "${WARPX_EXE}"
test -s "${REPO_ROOT}/scripts/run_rrea_local_field_quench_validation.py"
test -s "${REPO_ROOT}/cases/rrea/amrex_smoke/rrea_local_quench/inputs"

"${PYTHON_BIN}" -m py_compile \
    "${REPO_ROOT}/scripts/run_rrea_local_field_quench_validation.py"

"${PYTHON_BIN}" "${REPO_ROOT}/scripts/run_rrea_local_field_quench_validation.py" \
    --warpx-exe "${WARPX_EXE}" \
    --launcher srun \
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}" \
    --ranks 4 \
    --output-dir "${OUT}"

test -s "${OUT}/local_field_quench_validation_summary.json"
cat "${OUT}/local_field_quench_validation_summary.json"

date
echo "local field quench validation output: ${OUT}"
