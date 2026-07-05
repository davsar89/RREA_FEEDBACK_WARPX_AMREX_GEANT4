#!/usr/bin/env bash
#SBATCH --job-name=warpx_amrex_build
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_%j.err

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load CMake/3.31.3-GCCcore-14.2.0 Ninja/1.12.1-GCCcore-14.2.0 git/2.49.0-GCCcore-14.2.0

# The account login environment can carry Geant4/Xerces include paths from
# older projects. Keep the C++ build isolated so AMReX sees the system pthread
# headers and the MPI wrapper's own include paths.
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH INCLUDE OBJC_INCLUDE_PATH
export CFLAGS="${CFLAGS:-} -pthread"
export CXXFLAGS="${CXXFLAGS:-} -pthread"
export LDFLAGS="${LDFLAGS:-} -pthread"

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
SRC_ROOT="${SRC_ROOT:-${REMOTE_ROOT}/src_26_06}"
AMREX_SRC="${AMREX_SRC:-${SRC_ROOT}/AMReX-26.06}"
WARPX_SRC="${WARPX_SRC:-${SRC_ROOT}/WarpX-26.06}"
PREFIX_ROOT="${PREFIX_ROOT:-${REMOTE_ROOT}/opt_26_06}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
BUILD_ROOT="${BUILD_ROOT:-${SCRATCH_BASE}/warpx_amrex_build_${SLURM_JOB_ID:-manual}}"
RREA_WARPX_SRC="${RREA_WARPX_SRC:-${BUILD_ROOT}/WarpX-26.06-rrea-src}"

AMREX_PREFIX="${PREFIX_ROOT}/amrex-26.06-rz-mpi"
WARPX_PREFIX="${PREFIX_ROOT}/warpx-26.06-rz-mpi"
OVERLAY_PREFIX="${PREFIX_ROOT}/rrea-amrex-overlay-26.06-rz-mpi"
SMOKE_DIR="${REMOTE_ROOT}/runs/olivia_amrex_build_smoke_${SLURM_JOB_ID}"
PYTHON_BIN="${PYTHON_BIN:-/cluster/projects/nn9526k/dsarria/miniconda3/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

PARALLEL="${SLURM_CPUS_PER_TASK:-8}"

# Optimization flags for the RelWithDebInfo configs below. Default is -Ofast
# (= -O3 -ffast-math) with -march=native for max kernel performance, keeping -g
# (crash backtraces) and NDEBUG (asserts off). -march=native is safe because the
# build runs on a compute node of the same homogeneous partition the sim runs on.
#
# -Ofast/-ffast-math breaks strict IEEE semantics, but this was validated
# (2026-07-03): an E0=90 10 us probe built with -Ofast tracked the -O3 build
# bit-identically (to 5 sig figs) through the entire avalanche growth and peak
# (peak N within 0.15%), diverging only in the deep-quenched tail where N has
# collapsed ~100x to the macroparticle-noise floor. No NaN-sentinel breakage.
# User decision: small physical differences are acceptable -> -Ofast everywhere.
# Override with RREA_BUILD_OPT_FLAGS (e.g. '-O3 -g -DNDEBUG -march=native'
# for strict IEEE, or '-O2 -g -DNDEBUG' to fully revert).
OPT_FLAGS="${RREA_BUILD_OPT_FLAGS:--Ofast -g -DNDEBUG -march=native}"
echo "OPT_FLAGS=${OPT_FLAGS}"

mkdir -p "${BUILD_ROOT}" "${PREFIX_ROOT}" "${SMOKE_DIR}" "${REMOTE_ROOT}/logs"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "AMREX_SRC=${AMREX_SRC}"
echo "WARPX_SRC=${WARPX_SRC}"
echo "RREA_WARPX_SRC=${RREA_WARPX_SRC}"
echo "BUILD_ROOT=${BUILD_ROOT}"
echo "PREFIX_ROOT=${PREFIX_ROOT}"
echo "parallel=${PARALLEL}"

for path in "${REPO_ROOT}" "${AMREX_SRC}" "${WARPX_SRC}" "${REPO_ROOT}/native_amrex_rrea"; do
    if [[ ! -d "${path}" ]]; then
        echo "Missing required directory: ${path}" >&2
        exit 2
    fi
done

echo "== Toolchain =="
which gcc g++ mpicc mpicxx cmake ninja python3
"${PYTHON_BIN}" --version
gcc --version | head -1
mpicxx --version | head -1
cmake --version | head -1
ninja --version

echo "== Project Python checks =="
"${PYTHON_BIN}" -m py_compile \
    "${REPO_ROOT}/scripts/prepare_rrea_warpx_source.py" \
    "${REPO_ROOT}/scripts/run_rrea_constant_field_density_check.py" \
    "${REPO_ROOT}/scripts/validate_rrea_channel_rates_in_run.py"

echo "== Configure AMReX =="
cmake -S "${AMREX_SRC}" -B "${BUILD_ROOT}/amrex" -G Ninja \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_INSTALL_PREFIX="${AMREX_PREFIX}" \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpicxx \
    -DCMAKE_C_FLAGS="-pthread" \
    -DCMAKE_CXX_FLAGS="-pthread" \
    -DCMAKE_C_FLAGS_RELWITHDEBINFO="${OPT_FLAGS}" \
    -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="${OPT_FLAGS}" \
    -DCMAKE_EXE_LINKER_FLAGS="-pthread" \
    -DAMReX_PRECISION=DOUBLE \
    -DAMReX_PARTICLES_PRECISION=DOUBLE \
    -DAMReX_SPACEDIM=2 \
    -DAMReX_MPI=ON \
    -DAMReX_OMP=OFF \
    -DAMReX_PARTICLES=ON \
    -DAMReX_LINEAR_SOLVERS=ON \
    -DAMReX_FORTRAN=OFF \
    -DAMReX_GPU_BACKEND=NONE \
    -DAMReX_BUILD_SHARED_LIBS=OFF \
    -DAMReX_ENABLE_TESTS=OFF

echo "== Build/install AMReX =="
cmake --build "${BUILD_ROOT}/amrex" --parallel "${PARALLEL}"
cmake --install "${BUILD_ROOT}/amrex"
test -s "${AMREX_PREFIX}/lib/cmake/AMReX/AMReXConfig.cmake"

echo "== Configure RREA AMReX overlay =="
cmake -S "${REPO_ROOT}/native_amrex_rrea" -B "${BUILD_ROOT}/rrea_overlay" -G Ninja \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_INSTALL_PREFIX="${OVERLAY_PREFIX}" \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpicxx \
    -DCMAKE_C_FLAGS="-pthread" \
    -DCMAKE_CXX_FLAGS="-pthread" \
    -DCMAKE_C_FLAGS_RELWITHDEBINFO="${OPT_FLAGS}" \
    -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="${OPT_FLAGS}" \
    -DCMAKE_EXE_LINKER_FLAGS="-pthread" \
    -DAMReX_DIR="${AMREX_PREFIX}/lib/cmake/AMReX"

echo "== Build/install RREA AMReX overlay =="
cmake --build "${BUILD_ROOT}/rrea_overlay" --parallel "${PARALLEL}"
cmake --install "${BUILD_ROOT}/rrea_overlay"
OVERLAY_LIB="$(find "${OVERLAY_PREFIX}" -type f -name librrea_amrex_field_solver.a | sort | head -1)"
if [[ -z "${OVERLAY_LIB}" || ! -s "${OVERLAY_LIB}" ]]; then
    echo "Could not find installed RREA AMReX overlay library under ${OVERLAY_PREFIX}" >&2
    exit 3
fi
echo "OVERLAY_LIB=${OVERLAY_LIB}"

echo "== Prepare RREA-patched WarpX source =="
"${PYTHON_BIN}" "${REPO_ROOT}/scripts/prepare_rrea_warpx_source.py" \
    --warpx-source "${WARPX_SRC}" \
    --output-dir "${RREA_WARPX_SRC}" \
    --overlay-dir "${REPO_ROOT}/native_amrex_rrea" \
    --force
test -s "${RREA_WARPX_SRC}/Source/Rrea/RreaWarpXCoupling.cpp"
grep -R "RreaWarpXCoupling::GetInstance" \
    "${RREA_WARPX_SRC}/Source/FieldSolver/WarpXSolveFieldsES.cpp" \
    "${RREA_WARPX_SRC}/Source/Evolve/WarpXEvolve.cpp"

echo "== Configure WarpX RZ =="
cmake -S "${RREA_WARPX_SRC}" -B "${BUILD_ROOT}/warpx" -G Ninja \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_INSTALL_PREFIX="${WARPX_PREFIX}" \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpicxx \
    -DCMAKE_C_FLAGS="-pthread" \
    -DCMAKE_CXX_FLAGS="-pthread" \
    -DCMAKE_C_FLAGS_RELWITHDEBINFO="${OPT_FLAGS}" \
    -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="${OPT_FLAGS}" \
    -DCMAKE_EXE_LINKER_FLAGS="-pthread" \
    -DWarpX_DIMS=RZ \
    -DWarpX_PRECISION=DOUBLE \
    -DWarpX_PARTICLE_PRECISION=DOUBLE \
    -DWarpX_COMPUTE=OMP \
    -DWarpX_MPI=ON \
    -DWarpX_MPI_THREAD_MULTIPLE=ON \
    -DWarpX_OPENPMD=OFF \
    -DWarpX_QED=OFF \
    -DWarpX_FFT=OFF \
    -DWarpX_PYTHON=OFF \
    -DWarpX_EB=ON \
    -DWarpX_APP=ON \
    -DWarpX_LIB=ON \
    -DBUILD_TESTING=OFF \
    -DWarpX_amrex_internal=ON \
    -DWarpX_amrex_src="${AMREX_SRC}" \
    -DRREA_AMREX_OVERLAY="${REPO_ROOT}/native_amrex_rrea" \
    -DRREA_AMREX_BUILD_STANDALONE=OFF \
    -DRREA_AMREX_INSTALL=OFF

echo "== Build/install WarpX RZ =="
cmake --build "${BUILD_ROOT}/warpx" --parallel "${PARALLEL}"
cmake --install "${BUILD_ROOT}/warpx"

WARPX_EXE="$(find "${WARPX_PREFIX}/bin" -maxdepth 1 -type f -name 'warpx.rz*' -perm -u+x | sort | head -1)"
if [[ -z "${WARPX_EXE}" ]]; then
    echo "Could not find installed WarpX RZ executable under ${WARPX_PREFIX}/bin" >&2
    exit 3
fi
ln -sfn "${WARPX_EXE}" "${WARPX_PREFIX}/bin/warpx.rz"
echo "WARPX_EXE=${WARPX_EXE}"

echo "== WarpX one-step RZ smoke test =="
export OMP_NUM_THREADS="${SMOKE_OMP_THREADS:-2}"
cd "${SMOKE_DIR}"
RREA_SMOKE_INPUT="${REPO_ROOT}/cases/rrea/amrex_smoke/rrea_enabled/inputs"
RREA_SMOKE_SCHEDULE="${REPO_ROOT}/cases/rrea/amrex_smoke/rrea_enabled/three_seed_schedule.csv"
test -s "${RREA_SMOKE_INPUT}"
test -s "${RREA_SMOKE_SCHEDULE}"
srun --kill-on-bad-exit=1 -n 1 -c "${OMP_NUM_THREADS}" \
    "${WARPX_EXE}" \
    "${RREA_SMOKE_INPUT}" \
    "rrea.enable=0" \
    "rrea.seed_schedule_path=${RREA_SMOKE_SCHEDULE}" \
    "rrea_electrons.source_schedule_file=${RREA_SMOKE_SCHEDULE}" \
    max_step=1 \
    > warpx_smoke.out 2> warpx_smoke.err

test -s "${SMOKE_DIR}/warpx_used_inputs"
find "${SMOKE_DIR}" -maxdepth 3 -type f | sort | head -40

echo "== RREA-enabled WarpX smoke test =="
mkdir -p "${SMOKE_DIR}/rrea_enabled"
srun --kill-on-bad-exit=1 -n 1 -c "${OMP_NUM_THREADS}" \
    "${WARPX_EXE}" \
    "${RREA_SMOKE_INPUT}" \
    "rrea.seed_schedule_path=${RREA_SMOKE_SCHEDULE}" \
    "rrea_electrons.source_schedule_file=${RREA_SMOKE_SCHEDULE}" \
    "rrea.output_dir=${SMOKE_DIR}/rrea_enabled" \
    > rrea_smoke.out 2> rrea_smoke.err

grep -q "RREA coupling initialized: implicit conductivity Poisson" rrea_smoke.out
grep -q "RREA replacing WarpX electrostatic Poisson" rrea_smoke.out
grep -q "native_rrea_electrons_count=3" rrea_smoke.out
RREA_REDUCED="${SMOKE_DIR}/rrea_enabled/rrea_reduced.csv"
test -s "${RREA_REDUCED}"
"${PYTHON_BIN}" - <<PY
import csv
from pathlib import Path

path = Path("${RREA_REDUCED}")
rows = list(csv.DictReader(path.open()))
if not rows:
    raise SystemExit("missing RREA reduced rows")
row = rows[-1]
checks = {
    "injected_macro_count": int(float(row["injected_macro_count"])) == 3,
    "injected_physical_weight": abs(float(row["injected_physical_weight"]) - 6.0e6) < 0.5,
    "hook_call_count": int(float(row["hook_call_count"])) > 0,
    "poisson_replaced_count": int(float(row["poisson_replaced_count"])) > 0,
    "source_or_sigma": (
        float(row["total_S_positive_ion"]) > 0.0
        or float(row["total_S_low_electron"]) > 0.0
        or float(row["total_rho_fluid"]) != 0.0
        or float(row["max_sigma"]) > 0.0
    ),
}
for key in [
    "source_low_electron_relative_error",
    "source_positive_ion_relative_error",
    "source_direct_negative_ion_relative_error",
    "ionization_event_relative_error",
    "rho_fluid_charge_balance_relative_error",
]:
    if key in row:
        checks[key] = float(row[key]) <= 1.0e-8
failed = [name for name, ok in checks.items() if not ok]
if failed:
    raise SystemExit("RREA smoke checks failed: " + ",".join(failed))
print("RREA smoke checks passed", row)
PY
find "${SMOKE_DIR}/rrea_enabled" -maxdepth 4 -type f | sort | head -80

echo "== Done =="
date
echo "AMReX prefix: ${AMREX_PREFIX}"
echo "WarpX prefix: ${WARPX_PREFIX}"
echo "Overlay prefix: ${OVERLAY_PREFIX}"
echo "Smoke dir: ${SMOKE_DIR}"
