#!/usr/bin/env bash
#SBATCH --job-name=rrea_cd_build
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=rrea_cd_build_%j.out
#SBATCH --error=rrea_cd_build_%j.err

# Canonical source/archive-bound WarpX 26.06 + AMReX 26.06 production build.
# This is a build and smoke job, never a scientific C&D realization.

set -euo pipefail
umask 027

die()
{
    echo "ERROR: $*" >&2
    exit 2
}

require_absolute_file()
{
    local label="$1"
    local value="$2"
    [[ "${value}" == /* ]] || die "${label} must be an absolute path"
    [[ -f "${value}" ]] || die "${label} is not a file: ${value}"
}

require_absolute_directory()
{
    local label="$1"
    local value="$2"
    [[ "${value}" == /* ]] || die "${label} must be an absolute path"
    [[ -d "${value}" ]] || die "${label} is not a directory: ${value}"
}

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load Python/3.13.1-GCCcore-14.2.0

for command_name in cmake git mpicc mpicxx python3 realpath rsync sha256sum tar; do
    command -v "${command_name}" >/dev/null 2>&1 \
        || die "required build command is unavailable: ${command_name}"
done
PYTHON_BIN="${PYTHON_BIN:-$(command -v python3)}"
"${PYTHON_BIN}" -c \
    'import sys; raise SystemExit(0 if sys.version_info >= (3, 10) else 2)' \
    || die "Python 3.10 or newer is required for source preparation"

: "${SLURM_JOB_ID:?This launcher must run through Slurm}"
: "${RREA_SOURCE_ARCHIVE:?Set RREA_SOURCE_ARCHIVE to the immutable git archive}"
: "${RREA_SOURCE_ARCHIVE_SHA256_FILE:?Set RREA_SOURCE_ARCHIVE_SHA256_FILE to its one-line digest marker}"
: "${WARPX_SRC:?Set WARPX_SRC to the clean official WarpX 26.06 checkout}"
: "${AMREX_SRC:?Set AMREX_SRC to the clean official AMReX 26.06 checkout}"
: "${RREA_INSTALL_PARENT:?Set RREA_INSTALL_PARENT to an absolute project-filesystem directory}"
: "${RREA_SMOKE_TABLE_MANIFEST:?Set RREA_SMOKE_TABLE_MANIFEST to the frozen schema-6 production manifest}"

require_absolute_file "RREA_SOURCE_ARCHIVE" "${RREA_SOURCE_ARCHIVE}"
require_absolute_file "RREA_SOURCE_ARCHIVE_SHA256_FILE" "${RREA_SOURCE_ARCHIVE_SHA256_FILE}"
require_absolute_file "RREA_SMOKE_TABLE_MANIFEST" "${RREA_SMOKE_TABLE_MANIFEST}"
require_absolute_directory "WARPX_SRC" "${WARPX_SRC}"
require_absolute_directory "AMREX_SRC" "${AMREX_SRC}"
[[ "${RREA_INSTALL_PARENT}" == /* ]] \
    || die "RREA_INSTALL_PARENT must be an absolute path"

RREA_SOURCE_ARCHIVE="$(realpath -e "${RREA_SOURCE_ARCHIVE}")"
RREA_SOURCE_ARCHIVE_SHA256_FILE="$(realpath -e "${RREA_SOURCE_ARCHIVE_SHA256_FILE}")"
WARPX_SRC="$(realpath -e "${WARPX_SRC}")"
AMREX_SRC="$(realpath -e "${AMREX_SRC}")"
RREA_SMOKE_TABLE_MANIFEST="$(realpath -e "${RREA_SMOKE_TABLE_MANIFEST}")"
mkdir -p "${RREA_INSTALL_PARENT}"
RREA_INSTALL_PARENT="$(realpath -e "${RREA_INSTALL_PARENT}")"

mapfile -t archive_digest_lines < "${RREA_SOURCE_ARCHIVE_SHA256_FILE}"
[[ "${#archive_digest_lines[@]}" -eq 1 ]] \
    || die "source-archive digest marker must contain exactly one line"
SOURCE_ARCHIVE_SHA256="${archive_digest_lines[0]%$'\r'}"
[[ "${SOURCE_ARCHIVE_SHA256}" =~ ^[0-9a-f]{64}$ ]] \
    || die "source-archive digest marker must contain one lowercase SHA-256 and nothing else"
ACTUAL_SOURCE_ARCHIVE_SHA256="$(sha256sum "${RREA_SOURCE_ARCHIVE}" | awk '{print $1}')"
[[ "${ACTUAL_SOURCE_ARCHIVE_SHA256}" == "${SOURCE_ARCHIVE_SHA256}" ]] \
    || die "source archive SHA-256 does not match its marker"

mapfile -t source_commit_lines < <(
    tar -xOf "${RREA_SOURCE_ARCHIVE}" CODEX_SOURCE_COMMIT
)
[[ "${#source_commit_lines[@]}" -eq 1 ]] \
    || die "archive CODEX_SOURCE_COMMIT must contain exactly one line"
SOURCE_COMMIT="${source_commit_lines[0]%$'\r'}"
[[ "${SOURCE_COMMIT}" =~ ^[0-9a-f]{40}$ ]] \
    || die "archive CODEX_SOURCE_COMMIT must be exactly 40 lowercase hexadecimal characters"

EXPECTED_WARPX_COMMIT="8f3ee117692d653904fdb096dcbb3647554d143e"
EXPECTED_AMREX_COMMIT="bf15fdce52093c715a1dd9a9da64ba66f0233be1"
[[ "$(git -C "${WARPX_SRC}" rev-parse HEAD)" == "${EXPECTED_WARPX_COMMIT}" ]] \
    || die "WARPX_SRC is not the pinned official WarpX 26.06 commit"
[[ "$(git -C "${AMREX_SRC}" rev-parse HEAD)" == "${EXPECTED_AMREX_COMMIT}" ]] \
    || die "AMREX_SRC is not the pinned official AMReX 26.06 commit"
[[ -z "$(git -C "${WARPX_SRC}" status --porcelain --untracked-files=all)" ]] \
    || die "WARPX_SRC must be a clean checkout"
[[ -z "$(git -C "${AMREX_SRC}" status --porcelain --untracked-files=all)" ]] \
    || die "AMREX_SRC must be a clean checkout"

SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID}}}"
[[ "${SCRATCH_BASE}" == /* ]] || die "Slurm scratch path must be absolute"
BUILD_ROOT="${SCRATCH_BASE}/rrea_cd_build_${SLURM_JOB_ID}"
[[ ! -e "${BUILD_ROOT}" ]] || die "refusing to reuse build root: ${BUILD_ROOT}"
mkdir -p "${BUILD_ROOT}"

PREFIX_ROOT="${RREA_INSTALL_PARENT}/rrea_cd_26_06_${SOURCE_COMMIT:0:12}_job${SLURM_JOB_ID}"
[[ ! -e "${PREFIX_ROOT}" ]] || die "refusing to reuse install prefix: ${PREFIX_ROOT}"
mkdir -p "${PREFIX_ROOT}"

ARCHIVE_CHECKOUT="${BUILD_ROOT}/source_archive_checkout"
mkdir -p "${ARCHIVE_CHECKOUT}"
tar -xf "${RREA_SOURCE_ARCHIVE}" -C "${ARCHIVE_CHECKOUT}"
REPO_ROOT="${ARCHIVE_CHECKOUT}"
[[ "$(<"${REPO_ROOT}/CODEX_SOURCE_COMMIT")" == "${SOURCE_COMMIT}" ]] \
    || die "extracted CODEX_SOURCE_COMMIT differs from the authenticated archive"

ARCHIVED_LAUNCHER_SHA256="$(
    tar -xOf "${RREA_SOURCE_ARCHIVE}" cluster/olivia/slurm_build_warpx_lto_only.sbatch \
        | sha256sum \
        | awk '{print $1}'
)"
RUNNING_LAUNCHER_SHA256="$(sha256sum "${BASH_SOURCE[0]}" | awk '{print $1}')"
[[ "${RUNNING_LAUNCHER_SHA256}" == "${ARCHIVED_LAUNCHER_SHA256}" ]] \
    || die "running build launcher differs from the authenticated archive member"

PARALLEL="${SLURM_CPUS_PER_TASK:-16}"
OPT_FLAGS="${RREA_BUILD_OPT_FLAGS:--O3 -g -DNDEBUG -march=native}"
CMAKE_GENERATOR="${RREA_CMAKE_GENERATOR:-Unix Makefiles}"

PREPARED_SOURCE_ROOT="${PREFIX_ROOT}/prepared_sources"
RREA_WARPX_SRC="${PREPARED_SOURCE_ROOT}/WarpX-26.06"
PREPARED_AMREX_SRC="${PREPARED_SOURCE_ROOT}/AMReX-26.06"
EVIDENCE_DIR="${PREFIX_ROOT}/evidence"
WARPX_PREFIX="${PREFIX_ROOT}/warpx-26.06-rz-mpi"
SMOKE_DIR="${PREFIX_ROOT}/smoke"
mkdir -p "${PREPARED_SOURCE_ROOT}" "${EVIDENCE_DIR}" "${SMOKE_DIR}"

"${PYTHON_BIN}" "${REPO_ROOT}/scripts/prepare_rrea_warpx_source.py" \
    --warpx-source "${WARPX_SRC}" \
    --output-dir "${RREA_WARPX_SRC}" \
    --overlay-dir "${REPO_ROOT}/native_amrex_rrea" \
    --force
rsync -a --delete --exclude='.git/' "${AMREX_SRC}/" "${PREPARED_AMREX_SRC}/"

MPI_CXX_COMMAND="$(command -v mpicxx)"
COMPILER_IDENTITY="${EVIDENCE_DIR}/compiler_identity.txt"
MODULE_ENVIRONMENT="${EVIDENCE_DIR}/module_environment.txt"
{
    "${MPI_CXX_COMMAND}" --version
    "${PYTHON_BIN}" --version
    cmake --version
    git --version
} > "${COMPILER_IDENTITY}"
{
    echo "required_module_stack=NRIS/CPU,foss/2025a"
    echo "loaded_modules_begin"
    module -t list 2>&1 || true
    echo "loaded_modules_end"
    echo "SOURCE_COMMIT=${SOURCE_COMMIT}"
    echo "SOURCE_ARCHIVE_SHA256=${SOURCE_ARCHIVE_SHA256}"
    echo "WARPX_UPSTREAM_COMMIT=${EXPECTED_WARPX_COMMIT}"
    echo "AMREX_UPSTREAM_COMMIT=${EXPECTED_AMREX_COMMIT}"
    echo "CMAKE_GENERATOR=${CMAKE_GENERATOR}"
    echo "OPT_FLAGS=${OPT_FLAGS}"
    echo "PARALLEL=${PARALLEL}"
} > "${MODULE_ENVIRONMENT}"

BUILD_LOG="${EVIDENCE_DIR}/build.log"
{
    echo "Job ${SLURM_JOB_ID} on $(hostname)"
    date --iso-8601=seconds
    echo "SOURCE_COMMIT=${SOURCE_COMMIT}"
    echo "SOURCE_ARCHIVE_SHA256=${SOURCE_ARCHIVE_SHA256}"
    echo "PREFIX_ROOT=${PREFIX_ROOT}"
    echo "BUILD_ROOT=${BUILD_ROOT}"

    cmake -S "${RREA_WARPX_SRC}" -B "${BUILD_ROOT}/warpx" \
        -G "${CMAKE_GENERATOR}" \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="${WARPX_PREFIX}" \
        -DCMAKE_C_COMPILER=mpicc \
        -DCMAKE_CXX_COMPILER=mpicxx \
        -DCMAKE_C_FLAGS="-pthread" \
        -DCMAKE_CXX_FLAGS="-pthread" \
        -DCMAKE_C_FLAGS_RELEASE="${OPT_FLAGS}" \
        -DCMAKE_CXX_FLAGS_RELEASE="${OPT_FLAGS}" \
        -DCMAKE_EXE_LINKER_FLAGS="-pthread" \
        -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=ON \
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
        -DWarpX_amrex_src="${PREPARED_AMREX_SRC}" \
        -DRREA_AMREX_OVERLAY="${REPO_ROOT}/native_amrex_rrea" \
        -DRREA_AMREX_BUILD_TESTS=ON \
        -DRREA_AMREX_ENABLE_IPO=ON \
        -DRREA_AMREX_INSTALL=OFF \
        -DRREA_WARPX_BUILD_TRANSPORT_WORK_GRAPH_SMOKE=ON

    cmake --build "${BUILD_ROOT}/warpx" --parallel "${PARALLEL}"
    cmake --install "${BUILD_ROOT}/warpx"
} 2>&1 | tee "${BUILD_LOG}"

WARPX_EXE="$(
    find "${WARPX_PREFIX}/bin" -maxdepth 1 -type f -name 'warpx.rz*' -perm -u+x \
        | LC_ALL=C sort \
        | head -1
)"
[[ -n "${WARPX_EXE}" ]] || die "installed WarpX RZ executable was not found"
ln -sfn "${WARPX_EXE}" "${WARPX_PREFIX}/bin/warpx.rz"

CMAKE_CACHE="${EVIDENCE_DIR}/CMakeCache.txt"
cp -p "${BUILD_ROOT}/warpx/CMakeCache.txt" "${CMAKE_CACHE}"

NATIVE_ARTIFACT_DIR="${PREFIX_ROOT}/native_artifacts"
mkdir -p "${NATIVE_ARTIFACT_DIR}"
native_artifact_count=0
while IFS= read -r -d '' artifact; do
    relative="${artifact#"${BUILD_ROOT}/warpx/"}"
    destination="${NATIVE_ARTIFACT_DIR}/${relative}"
    mkdir -p "$(dirname "${destination}")"
    cp -p "${artifact}" "${destination}"
    native_artifact_count=$((native_artifact_count + 1))
done < <(
    find "${BUILD_ROOT}/warpx" -type f \
        \( -name 'librrea_amrex_field_solver*.a' \
        -o -name 'rrea_*_smoke' \
        -o -name 'rrea_*_smoke_rz' \
        -o -name 'rrea_interaction_table_probe' \) \
        -print0
)
[[ "${native_artifact_count}" -gt 1 ]] \
    || die "native RREA library/smoke artifacts were not built"

# Every native smoke must PASS on every build, not merely compile. The two
# table-loading smokes take the frozen schema-6 manifest as argv[1]; the rest
# take none. The find also picks up the production-linked overlay copy of the
# work-graph smoke in bin/ -- the only binary exercising the real lib_RZ
# transport objects -- and runs both copies deliberately.
mkdir -p "${BUILD_ROOT}/native_smoke_cwd"
cd "${BUILD_ROOT}/native_smoke_cwd"
native_smoke_count=0
while IFS= read -r -d '' smoke_binary; do
    case "$(basename "${smoke_binary}")" in
        rrea_interaction_tables_smoke|rrea_scattering_sampler_smoke)
            "${smoke_binary}" "${RREA_SMOKE_TABLE_MANIFEST}" \
                || die "native smoke failed: ${smoke_binary}"
            ;;
        *)
            "${smoke_binary}" \
                || die "native smoke failed: ${smoke_binary}"
            ;;
    esac
    native_smoke_count=$((native_smoke_count + 1))
done < <(
    find "${BUILD_ROOT}/warpx" -type f \
        \( -name 'rrea_*_smoke' -o -name 'rrea_*_smoke_rz' \) \
        -perm -u+x -print0
)
# 19 ctest-registered natives plus the two production-linked overlay twins
# (work-graph and charged-interleave) that compile the transport headers in
# the exact environment the shipped lib_RZ objects use.
[[ "${native_smoke_count}" -ge 21 ]] \
    || die "expected at least 21 native smoke executions, ran ${native_smoke_count}"
echo "NATIVE_SMOKES_PASSED=${native_smoke_count}"

RREA_SMOKE_INPUT="${REPO_ROOT}/cases/rrea/amrex_smoke/rrea_enabled/inputs"
RREA_SMOKE_SCHEDULE="${REPO_ROOT}/cases/rrea/amrex_smoke/rrea_enabled/three_seed_schedule.csv"
export OMP_NUM_THREADS="${SMOKE_OMP_THREADS:-2}"
cd "${SMOKE_DIR}"
srun --kill-on-bad-exit=1 -n 1 -c "${OMP_NUM_THREADS}" \
    "${WARPX_EXE}" \
    "${RREA_SMOKE_INPUT}" \
    rrea.enable=0 \
    "rrea.seed_schedule_path=${RREA_SMOKE_SCHEDULE}" \
    "rrea_electrons.source_schedule_file=${RREA_SMOKE_SCHEDULE}" \
    max_step=1 \
    > warpx_smoke.out 2> warpx_smoke.err
[[ -s warpx_used_inputs ]] || die "WarpX control smoke did not write used inputs"

mkdir -p rrea_enabled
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
[[ -s rrea_enabled/rrea_reduced.csv ]] \
    || die "RREA build smoke did not write its reduced diagnostic"

{
    echo "BUILD_AND_SMOKE_STATUS=PASS"
    date --iso-8601=seconds
} >> "${BUILD_LOG}"

echo "SOURCE_COMMIT=${SOURCE_COMMIT}"
echo "PREPARED_SOURCE_ROOT=${PREPARED_SOURCE_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "PREFIX_ROOT=${PREFIX_ROOT}"
