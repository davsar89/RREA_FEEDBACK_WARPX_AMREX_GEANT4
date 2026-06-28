#!/usr/bin/env bash
#SBATCH --job-name=gourbin_amrex_solver
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_amrex_solver_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_amrex_solver_%j.err

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load CMake/3.31.3-GCCcore-14.2.0 Ninja/1.12.1-GCCcore-14.2.0 git/2.49.0-GCCcore-14.2.0

# Keep inherited project environments from leaking headers into AMReX builds.
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH INCLUDE OBJC_INCLUDE_PATH
export CFLAGS="${CFLAGS:-} -pthread"
export CXXFLAGS="${CXXFLAGS:-} -pthread"
export LDFLAGS="${LDFLAGS:-} -pthread"

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
PREFIX_ROOT="${PREFIX_ROOT:-${REMOTE_ROOT}/opt_26_06}"
AMREX_PREFIX="${AMREX_PREFIX:-${PREFIX_ROOT}/amrex-26.06-rz-mpi}"
OVERLAY_PREFIX="${OVERLAY_PREFIX:-${PREFIX_ROOT}/gourbin-amrex-standalone-26.06-rz-mpi}"
BUILD_ROOT="${BUILD_ROOT:-${REMOTE_ROOT}/builds_26_06/gourbin_standalone_${SLURM_JOB_ID}}"
RUN_MODE="${GOURBIN_STANDALONE_MODE:-smoke}"
RUN_NTASKS="${RUN_NTASKS:-${SLURM_NTASKS:-1}}"
RUN_CPUS_PER_TASK="${RUN_CPUS_PER_TASK:-${SLURM_CPUS_PER_TASK:-1}}"
BUILD_PARALLEL="${BUILD_PARALLEL:-${SLURM_CPUS_ON_NODE:-16}}"
OUTPUT_DIR="${GOURBIN_OUTPUT_DIR:-${REMOTE_ROOT}/runs/gourbin_amrex_standalone_${RUN_MODE}_${SLURM_JOB_ID}}"
EXTRA_ARGS="${GOURBIN_EXTRA_ARGS:-}"

mkdir -p "${REMOTE_ROOT}/logs" "${BUILD_ROOT}" "${OVERLAY_PREFIX}" "${OUTPUT_DIR}"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "AMREX_PREFIX=${AMREX_PREFIX}"
echo "OVERLAY_PREFIX=${OVERLAY_PREFIX}"
echo "BUILD_ROOT=${BUILD_ROOT}"
echo "RUN_MODE=${RUN_MODE}"
echo "RUN_NTASKS=${RUN_NTASKS}"
echo "RUN_CPUS_PER_TASK=${RUN_CPUS_PER_TASK}"
echo "BUILD_PARALLEL=${BUILD_PARALLEL}"
echo "OUTPUT_DIR=${OUTPUT_DIR}"
echo "EXTRA_ARGS=${EXTRA_ARGS}"

for path in "${REPO_ROOT}/native_amrex_gourbin" "${AMREX_PREFIX}/lib/cmake/AMReX"; do
    if [[ ! -d "${path}" ]]; then
        echo "Missing required directory: ${path}" >&2
        exit 2
    fi
done

echo "== Toolchain =="
which gcc g++ mpicc mpicxx cmake ninja
gcc --version | head -1
mpicxx --version | head -1
cmake --version | head -1
ninja --version

echo "== Configure standalone Gourbin AMReX solver =="
cmake -S "${REPO_ROOT}/native_amrex_gourbin" -B "${BUILD_ROOT}" -G Ninja \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_INSTALL_PREFIX="${OVERLAY_PREFIX}" \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpicxx \
    -DCMAKE_C_FLAGS="-pthread" \
    -DCMAKE_CXX_FLAGS="-pthread" \
    -DCMAKE_EXE_LINKER_FLAGS="-pthread" \
    -DAMReX_DIR="${AMREX_PREFIX}/lib/cmake/AMReX" \
    -DGOURBIN_AMREX_BUILD_STANDALONE=ON

echo "== Build/install standalone Gourbin AMReX solver =="
cmake --build "${BUILD_ROOT}" --parallel "${BUILD_PARALLEL}"
cmake --install "${BUILD_ROOT}"

EXE="${OVERLAY_PREFIX}/bin/gourbin_amrex_standalone"
if [[ ! -x "${EXE}" ]]; then
    echo "Missing executable after install: ${EXE}" >&2
    exit 3
fi

echo "== Run standalone Gourbin AMReX solver =="
export OMP_NUM_THREADS="${RUN_CPUS_PER_TASK}"
cd "${OUTPUT_DIR}"
# shellcheck disable=SC2086
srun --kill-on-bad-exit=1 -n "${RUN_NTASKS}" -c "${RUN_CPUS_PER_TASK}" \
    "${EXE}" \
    --mode="${RUN_MODE}" \
    --output-dir="${OUTPUT_DIR}" \
    --quiet \
    ${EXTRA_ARGS}

echo "== Summary =="
test -s "${OUTPUT_DIR}/summary.csv"
cat "${OUTPUT_DIR}/summary.csv"
if [[ -s "${OUTPUT_DIR}/run_metadata.json" ]]; then
    cat "${OUTPUT_DIR}/run_metadata.json"
fi
find "${OUTPUT_DIR}" -maxdepth 2 -type f | sort | head -80

echo "== Done =="
date
echo "Output dir: ${OUTPUT_DIR}"
