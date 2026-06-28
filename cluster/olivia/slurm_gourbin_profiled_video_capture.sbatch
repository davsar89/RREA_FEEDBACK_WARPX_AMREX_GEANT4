#!/usr/bin/env bash
#SBATCH --job-name=g_prof_video
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_prof_video_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_prof_video_%j.err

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

PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_video_capture_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${PROFILED_VIDEO_SCRATCH_OUT:-${SCRATCH_BASE}/profiled_video_capture_${SLURM_JOB_ID:-manual}}"
mkdir -p "${OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

stage_video_outputs() {
    local status=$?
    mkdir -p "${PERMANENT_OUT}"
    if [[ -d "${OUT}" ]]; then
        rsync -a --prune-empty-dirs \
            --include='*/' \
            --include='*.json' \
            --include='*.csv' \
            --include='*.txt' \
            --include='*.log' \
            --include='*.mp4' \
            --include='*.png' \
            --exclude='*.bin' \
            --exclude='*.npz' \
            --exclude='gourbin_diag/***' \
            --exclude='*' \
            "${OUT}/" "${PERMANENT_OUT}/" || true
    fi
    printf '%s\n' "${OUT}" > "${PERMANENT_OUT}/scratch_output_path.txt"
    printf '%s\n' "${status}" > "${PERMANENT_OUT}/job_exit_status.txt"
    exit "${status}"
}
trap stage_video_outputs EXIT

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "PYTHON_BIN=${PYTHON_BIN}"
echo "OUT=${OUT}"
echo "PERMANENT_OUT=${PERMANENT_OUT}"
echo "SCRATCH_BASE=${SCRATCH_BASE}"
echo "Reminder: run OLIVIA cost and dusage before submitting this job."

test -x "${WARPX_EXE}"
test -s EFIELD_profile/digitized_efield_profile.csv
test -s EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
test -s "${PROFILED_INTERACTION_MANIFEST:-gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json}"

"${PYTHON_BIN}" -m py_compile \
    scripts/gourbin_profiled_atmosphere.py \
    scripts/run_gourbin_profiled_video_capture.py

CAPTURE_ARGS=(
    scripts/run_gourbin_profiled_video_capture.py
    --warpx-exe "${WARPX_EXE}" \
    --output-dir "${OUT}" \
    --manifest "${PROFILED_INTERACTION_MANIFEST:-gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json}" \
    --launcher srun \
    --ranks "${SLURM_NTASKS:-8}" \
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}" \
    --video-mode "${PROFILED_VIDEO_MODE:-tracer}" \
    --e0-peak-kv-per-m "${PROFILED_VIDEO_E0_KV_PER_M:-81.0}" \
    --macro-count "${PROFILED_VIDEO_MACRO_COUNT:-10000}" \
    --n-cell-r "${PROFILED_VIDEO_N_CELL_R:-240}" \
    --n-cell-z "${PROFILED_VIDEO_N_CELL_Z:-1000}" \
    --video-nr "${PROFILED_VIDEO_NR:-600}" \
    --video-nz "${PROFILED_VIDEO_NZ:-700}" \
    --video-r-min-m "${PROFILED_VIDEO_R_MIN_M:-0}" \
    --video-r-max-m "${PROFILED_VIDEO_R_MAX_M:-300}" \
    --video-z-min-m "${PROFILED_VIDEO_Z_MIN_M:-0}" \
    --video-z-max-m "${PROFILED_VIDEO_Z_MAX_M:-7000}" \
    --stop-time-s "${PROFILED_VIDEO_STOP_TIME_S:-1.0e-4}" \
    --dt-s "${PROFILED_VIDEO_DT_S:-2.5e-9}" \
    --diag-interval "${PROFILED_VIDEO_DIAG_INTERVAL:-1000000000}" \
    --seed-time-window-s "${PROFILED_VIDEO_SEED_TIME_WINDOW_S:-0}"
)
if [[ -n "${PROFILED_VIDEO_INJECTED_REAL_ELECTRONS:-}" ]]; then
    CAPTURE_ARGS+=(--injected-real-electrons "${PROFILED_VIDEO_INJECTED_REAL_ELECTRONS}")
fi
if [[ -n "${PROFILED_VIDEO_CLOUD_CURRENT_CLOSURE:-}" ]]; then
    CAPTURE_ARGS+=(--cloud-current-closure "${PROFILED_VIDEO_CLOUD_CURRENT_CLOSURE}")
fi
if [[ -n "${PROFILED_VIDEO_EXTRA_WARPX_ARGS:-}" ]]; then
    # Space-separated single-token WarpX overrides, for example:
    # PROFILED_VIDEO_EXTRA_WARPX_ARGS="gourbin.debug_disable_transport=1"
    read -r -a EXTRA_WARPX_ARGS <<< "${PROFILED_VIDEO_EXTRA_WARPX_ARGS}"
    for extra_arg in "${EXTRA_WARPX_ARGS[@]}"; do
        CAPTURE_ARGS+=(--extra-warpx-arg "${extra_arg}")
    done
fi

"${PYTHON_BIN}" "${CAPTURE_ARGS[@]}"

test -s "${OUT}/gourbin_video/video_frames.bin"
test -s "${OUT}/gourbin_video/video_frame_metadata.csv"
test -s "${OUT}/video_render_map.json"

module load matplotlib/3.10.3-gfbf-2025a
module load FFmpeg/7.0.2-GCCcore-13.3.0
RENDER_PYTHON_BIN="${RENDER_PYTHON_BIN:-$(command -v python3)}"
echo "RENDER_PYTHON_BIN=${RENDER_PYTHON_BIN}"
which ffmpeg
"${RENDER_PYTHON_BIN}" -m py_compile \
    scripts/render_gourbin_profiled_video.py

"${RENDER_PYTHON_BIN}" scripts/render_gourbin_profiled_video.py "${OUT}" \
    --output-dir "${OUT}/rendered_video" \
    --no-compact-npz \
    --r-max-display-m "${PROFILED_VIDEO_R_MAX_DISPLAY_M:-300}" \
    --electron-smooth-sigma "${PROFILED_VIDEO_ELECTRON_SMOOTH_SIGMA:-0.7}" \
    --field-smooth-sigma "${PROFILED_VIDEO_FIELD_SMOOTH_SIGMA:-0.3}" \
    --field-panel "${PROFILED_VIDEO_FIELD_PANEL:-both}" \
    --crf "${PROFILED_VIDEO_CRF:-14}" \
    --preset "${PROFILED_VIDEO_PRESET:-slow}" \
    --dpi "${PROFILED_VIDEO_DPI:-180}"

test -s "${OUT}/rendered_video/profiled_rrea_0_1us_r300_absE_24fps.mp4"
test -s "${OUT}/rendered_video/profiled_rrea_1_100us_r300_absE_24fps.mp4"
test -s "${OUT}/rendered_video/profiled_rrea_0_1us_r300_Efraction_24fps.mp4"
test -s "${OUT}/rendered_video/profiled_rrea_1_100us_r300_Efraction_24fps.mp4"
test -s "${OUT}/rendered_video/profiled_video_render_summary.json"
rm -f "${OUT}/gourbin_video/video_frames.bin"

if command -v ffprobe >/dev/null 2>&1; then
    ffprobe -v error -show_entries format=duration \
        -of default=noprint_wrappers=1:nokey=1 \
        "${OUT}/rendered_video/profiled_rrea_0_1us_r300_absE_24fps.mp4" \
        > "${OUT}/rendered_video/duration_0_1us_s.txt" || true
    ffprobe -v error -show_entries format=duration \
        -of default=noprint_wrappers=1:nokey=1 \
        "${OUT}/rendered_video/profiled_rrea_1_100us_r300_absE_24fps.mp4" \
        > "${OUT}/rendered_video/duration_1_100us_s.txt" || true
fi

rsync -a --prune-empty-dirs \
    --include='*/' \
    --include='*.json' \
    --include='*.csv' \
    --include='*.txt' \
    --include='*.log' \
    --include='*.mp4' \
    --include='*.png' \
    --exclude='*.bin' \
    --exclude='*.npz' \
    --exclude='gourbin_diag/***' \
    --exclude='*' \
    "${OUT}/" "${PERMANENT_OUT}/"
ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_video_capture_latest"
du -sh "${PERMANENT_OUT}" || true
find "${PERMANENT_OUT}" -type f | wc -l || true
date
echo "profiled video scratch output: ${OUT}"
echo "profiled video staged output: ${PERMANENT_OUT}"
