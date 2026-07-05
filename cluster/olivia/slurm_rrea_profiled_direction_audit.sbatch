#!/usr/bin/env bash
#SBATCH --job-name=g_prof_dir_audit
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=30G
#SBATCH --time=00:40:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_dir_audit_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_dir_audit_%j.err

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

PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_direction_audit_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${PROFILED_DIRECTION_AUDIT_SCRATCH_OUT:-${SCRATCH_BASE}/profiled_direction_audit_${SLURM_JOB_ID:-manual}}"
mkdir -p "${OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

stage_outputs() {
    local status=$?
    mkdir -p "${PERMANENT_OUT}"
    if [[ -d "${OUT}" ]]; then
        rsync -a --prune-empty-dirs \
            --include='*/' \
            --include='*.json' \
            --include='*.csv' \
            --include='*.txt' \
            --include='*.log' \
            --exclude='*.bin' \
            --exclude='*.npz' \
            --exclude='*.mp4' \
            --exclude='*.png' \
            --exclude='rrea_diag/***' \
            --exclude='*' \
            "${OUT}/" "${PERMANENT_OUT}/" || true
    fi
    printf '%s\n' "${OUT}" > "${PERMANENT_OUT}/scratch_output_path.txt"
    printf '%s\n' "${status}" > "${PERMANENT_OUT}/job_exit_status.txt"
    exit "${status}"
}
trap stage_outputs EXIT

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "Reminder: run OLIVIA cost and dusage before submitting this job."

test -x "${WARPX_EXE}"
test -s EFIELD_profile/digitized_efield_profile.csv
test -s EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
test -s "${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}"

"${PYTHON_BIN}" -m py_compile \
    scripts/rrea_profiled_atmosphere.py \
    scripts/run_rrea_profiled_video_capture.py

run_case() {
    local name="$1"
    local mode="$2"
    local injected="$3"
    local closure="$4"
    shift 4
    local case_out="${OUT}/${name}"
    mkdir -p "${case_out}"
    echo "Running direction audit case: ${name}"
    "${PYTHON_BIN}" scripts/run_rrea_profiled_video_capture.py \
        --warpx-exe "${WARPX_EXE}" \
        --output-dir "${case_out}" \
        --manifest "${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}" \
        --launcher srun \
        --ranks "${SLURM_NTASKS:-8}" \
        --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}" \
        --video-mode "${mode}" \
        --e0-peak-kv-per-m "${PROFILED_DIRECTION_AUDIT_E0_KV_PER_M:-81.0}" \
        --macro-count "${PROFILED_DIRECTION_AUDIT_MACRO_COUNT:-10000}" \
        --injected-real-electrons "${injected}" \
        --cloud-current-closure "${closure}" \
        --n-cell-r "${PROFILED_DIRECTION_AUDIT_N_CELL_R:-240}" \
        --n-cell-z "${PROFILED_DIRECTION_AUDIT_N_CELL_Z:-1000}" \
        --video-nr "${PROFILED_DIRECTION_AUDIT_VIDEO_NR:-96}" \
        --video-nz "${PROFILED_DIRECTION_AUDIT_VIDEO_NZ:-160}" \
        --video-r-min-m 0 \
        --video-r-max-m "${PROFILED_DIRECTION_AUDIT_R_MAX_M:-300}" \
        --video-z-min-m 0 \
        --video-z-max-m "${PROFILED_DIRECTION_AUDIT_Z_MAX_M:-7000}" \
        --stop-time-s "${PROFILED_DIRECTION_AUDIT_STOP_TIME_S:-1.1e-6}" \
        --early-stop-s "${PROFILED_DIRECTION_AUDIT_EARLY_STOP_S:-1.0e-6}" \
        --dt-s "${PROFILED_DIRECTION_AUDIT_DT_S:-2.5e-9}" \
        --early-frames "${PROFILED_DIRECTION_AUDIT_EARLY_FRAMES:-48}" \
        --late-frames "${PROFILED_DIRECTION_AUDIT_LATE_FRAMES:-2}" \
        --diag-interval "${PROFILED_DIRECTION_AUDIT_DIAG_INTERVAL:-1000000000}" \
        "$@"
    test -s "${case_out}/rrea_video/particle_moments.csv"
    test -s "${case_out}/rrea_video/field_direction_moments.csv"
    rm -f "${case_out}/rrea_video/video_frames.bin"
}

run_case ballistic_low_weight tracer 10000 0 \
    --extra-warpx-arg rrea.debug_disable_transport=1
run_case transport_low_weight tracer 10000 0
run_case high_weight_short quench "${PROFILED_DIRECTION_AUDIT_HIGH_WEIGHT_ELECTRONS:-6.042963902381328e16}" 1

ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_direction_audit_latest"
du -sh "${OUT}" || true
find "${OUT}" -type f | wc -l || true
date
echo "profiled direction audit scratch output: ${OUT}"
echo "profiled direction audit staged output: ${PERMANENT_OUT}"
