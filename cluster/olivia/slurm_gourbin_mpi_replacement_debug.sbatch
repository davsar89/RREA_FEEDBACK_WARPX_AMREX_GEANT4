#!/usr/bin/env bash
#SBATCH --job-name=gourbin_mpi_dbg
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_mpi_debug_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_mpi_debug_%j.err

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load CMake/3.31.3-GCCcore-14.2.0 Ninja/1.12.1-GCCcore-14.2.0 git/2.49.0-GCCcore-14.2.0

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
WARPX_EXE="${GOURBIN_WARPX_EXE:-${REMOTE_ROOT}/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz}"
INPUT="${GOURBIN_DEBUG_INPUT:-${REPO_ROOT}/cases/gourbin_2024/amrex_smoke/gourbin_transport/inputs}"
OUT="${GOURBIN_DEBUG_OUT:-${REMOTE_ROOT}/runs/gourbin_mpi_replacement_debug_${SLURM_JOB_ID}}"
RANKS="${GOURBIN_DEBUG_RANKS:-2}"
CPUS_PER_RANK="${GOURBIN_DEBUG_CPUS_PER_RANK:-${SLURM_CPUS_PER_TASK:-1}}"
TRANSPORT_MODE="${GOURBIN_DEBUG_TRANSPORT_MODE:-above_cutoff}"

DEBUG_DISABLE_TRANSPORT="${GOURBIN_DEBUG_DISABLE_TRANSPORT:-0}"
DEBUG_DISABLE_DIAGNOSTICS="${GOURBIN_DEBUG_DISABLE_DIAGNOSTICS:-0}"
DEBUG_DISABLE_CHECKPOINT="${GOURBIN_DEBUG_DISABLE_CHECKPOINT:-0}"
DEBUG_SKIP_POISSON_SOLVE="${GOURBIN_DEBUG_SKIP_POISSON_SOLVE:-0}"
DEBUG_DISABLE_FIELD_COPYBACK="${GOURBIN_DEBUG_DISABLE_FIELD_COPYBACK:-0}"
FORCE_FIELD_ADAPTERS="${GOURBIN_FORCE_FIELD_ADAPTERS:-0}"
DIAG_INTERVAL="${GOURBIN_DEBUG_DIAG_INTERVAL:-1}"
EXTRA_ARGS="${GOURBIN_DEBUG_EXTRA_ARGS:-}"

mkdir -p "${OUT}" "${REMOTE_ROOT}/logs"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "INPUT=${INPUT}"
echo "OUT=${OUT}"
echo "RANKS=${RANKS}"
echo "TRANSPORT_MODE=${TRANSPORT_MODE}"
echo "Reminder: read OLIVIA docs, copy local code, and run cost before submitting this Slurm job."

test -x "${WARPX_EXE}"
test -s "${INPUT}"

cd "${REPO_ROOT}"

srun --kill-on-bad-exit=1 -n "${RANKS}" -c "${CPUS_PER_RANK}" \
    "${WARPX_EXE}" "${INPUT}" \
    "gourbin.output_dir=${OUT}" \
    "gourbin.debug_mpi_trace=1" \
    "gourbin.debug_mpi_trace_dir=${OUT}/mpi_trace" \
    "gourbin.debug_disable_transport=${DEBUG_DISABLE_TRANSPORT}" \
    "gourbin.debug_disable_diagnostics=${DEBUG_DISABLE_DIAGNOSTICS}" \
    "gourbin.debug_disable_checkpoint=${DEBUG_DISABLE_CHECKPOINT}" \
    "gourbin.debug_skip_poisson_solve=${DEBUG_SKIP_POISSON_SOLVE}" \
    "gourbin.debug_disable_field_copyback=${DEBUG_DISABLE_FIELD_COPYBACK}" \
    "gourbin.force_field_adapters=${FORCE_FIELD_ADAPTERS}" \
    "gourbin.transport_test_mode=${TRANSPORT_MODE}" \
    "gourbin.diag_interval=${DIAG_INTERVAL}" \
    ${EXTRA_ARGS}

echo "Trace files:"
find "${OUT}/mpi_trace" -maxdepth 1 -type f -name 'rank_*.log' -print | sort
date
echo "Gourbin MPI replacement debug output: ${OUT}"
