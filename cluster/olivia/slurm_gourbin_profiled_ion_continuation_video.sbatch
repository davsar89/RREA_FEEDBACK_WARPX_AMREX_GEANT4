#!/usr/bin/env bash
#SBATCH --job-name=g_prof_ionvid
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_prof_ionvid_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_prof_ionvid_%j.err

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

PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_ion_continuation_video_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${PROFILED_ION_VIDEO_SCRATCH_OUT:-${SCRATCH_BASE}/profiled_ion_continuation_video_${SLURM_JOB_ID:-manual}}"
CAPTURE_OUT="${OUT}/capture"
CONTINUATION_OUT="${OUT}/fluid_continuation"
mkdir -p "${CAPTURE_OUT}" "${CONTINUATION_OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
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
trap stage_outputs EXIT

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "PYTHON_BIN=${PYTHON_BIN}"
echo "OUT=${OUT}"
echo "PERMANENT_OUT=${PERMANENT_OUT}"
echo "Reminder: run OLIVIA cost and dusage before submitting this job."

test -x "${WARPX_EXE}"
test -s EFIELD_profile/digitized_efield_profile.csv
test -s EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
test -s "${PROFILED_INTERACTION_MANIFEST:-gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json}"

"${PYTHON_BIN}" -m py_compile \
    scripts/gourbin_profiled_atmosphere.py \
    scripts/run_gourbin_profiled_video_capture.py \
    scripts/run_gourbin_post_avalanche_fluid_continuation.py

CAPTURE_ARGS=(
    scripts/run_gourbin_profiled_video_capture.py
    --warpx-exe "${WARPX_EXE}"
    --output-dir "${CAPTURE_OUT}"
    --manifest "${PROFILED_INTERACTION_MANIFEST:-gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json}"
    --launcher srun
    --ranks "${SLURM_NTASKS:-8}"
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-2}"
    --video-mode "${PROFILED_VIDEO_MODE:-tracer}"
    --e0-peak-kv-per-m "${PROFILED_VIDEO_E0_KV_PER_M:-81.0}"
    --macro-count "${PROFILED_VIDEO_MACRO_COUNT:-10000}"
    --injected-real-electrons "${PROFILED_VIDEO_INJECTED_REAL_ELECTRONS:-10000}"
    --n-cell-r "${PROFILED_VIDEO_N_CELL_R:-240}"
    --n-cell-z "${PROFILED_VIDEO_N_CELL_Z:-1000}"
    --video-nr "${PROFILED_VIDEO_NR:-600}"
    --video-nz "${PROFILED_VIDEO_NZ:-700}"
    --video-r-min-m "${PROFILED_VIDEO_R_MIN_M:-0}"
    --video-r-max-m "${PROFILED_VIDEO_R_MAX_M:-300}"
    --video-z-min-m "${PROFILED_VIDEO_Z_MIN_M:-0}"
    --video-z-max-m "${PROFILED_VIDEO_Z_MAX_M:-7000}"
    --dt-s "${PROFILED_VIDEO_DT_S:-2.5e-9}"
    --diag-interval "${PROFILED_VIDEO_DIAG_INTERVAL:-1000000000}"
    --seed-time-window-s "${PROFILED_VIDEO_SEED_TIME_WINDOW_S:-0}"
    --adaptive-handoff
    --handoff-overshoot-m "${PROFILED_HANDOFF_OVERSHOOT_M:-100}"
    --handoff-vz-fraction-c "${PROFILED_HANDOFF_VZ_FRACTION_C:-0.9}"
    --handoff-min-s "${PROFILED_HANDOFF_MIN_S:-1.0e-6}"
    --handoff-max-s "${PROFILED_HANDOFF_MAX_S:-5.0e-6}"
    --early-frames "${PROFILED_VIDEO_EARLY_FRAMES:-240}"
    --late-frames "${PROFILED_VIDEO_CAPTURE_HOLD_FRAMES:-2}"
    --extra-warpx-arg "gourbin.ion_mobility_model=absolute"
    --extra-warpx-arg "gourbin.positive_ion_reduced_mobility_stp_m2_per_vs=${PROFILED_POS_ION_K0:-1.4e-4}"
    --extra-warpx-arg "gourbin.negative_ion_reduced_mobility_stp_m2_per_vs=${PROFILED_NEG_ION_K0:-1.9e-4}"
    --extra-warpx-arg "gourbin.ion_mobility_density_ratio_floor=${PROFILED_ION_DENSITY_RATIO_FLOOR:-0.05}"
)
if [[ -n "${PROFILED_VIDEO_CLOUD_CURRENT_CLOSURE:-}" ]]; then
    CAPTURE_ARGS+=(--cloud-current-closure "${PROFILED_VIDEO_CLOUD_CURRENT_CLOSURE}")
fi

"${PYTHON_BIN}" "${CAPTURE_ARGS[@]}"

test -s "${CAPTURE_OUT}/gourbin_video/video_frames.bin"
test -s "${CAPTURE_OUT}/gourbin_video/video_frame_metadata.csv"
test -s "${CAPTURE_OUT}/profiled_video_capture_summary.json"
test -s "${CAPTURE_OUT}/fluid_continuation_handoff/fluid_continuation_state.bin"
test -s "${CAPTURE_OUT}/fluid_continuation_handoff/fluid_continuation_state.json"

module load matplotlib/3.10.3-gfbf-2025a
module load FFmpeg/7.0.2-GCCcore-13.3.0
RENDER_PYTHON_BIN="${RENDER_PYTHON_BIN:-$(command -v python3)}"
echo "RENDER_PYTHON_BIN=${RENDER_PYTHON_BIN}"
which ffmpeg

"${RENDER_PYTHON_BIN}" -m py_compile \
    scripts/render_gourbin_profiled_video.py

"${RENDER_PYTHON_BIN}" scripts/render_gourbin_profiled_video.py "${CAPTURE_OUT}" \
    --output-dir "${CAPTURE_OUT}/rendered_video" \
    --no-compact-npz \
    --r-max-display-m "${PROFILED_VIDEO_R_MAX_DISPLAY_M:-300}" \
    --electron-smooth-sigma "${PROFILED_VIDEO_ELECTRON_SMOOTH_SIGMA:-0.7}" \
    --field-smooth-sigma "${PROFILED_VIDEO_FIELD_SMOOTH_SIGMA:-0.3}" \
    --field-panel "${PROFILED_VIDEO_FIELD_PANEL:-all}" \
    --crf "${PROFILED_VIDEO_CRF:-14}" \
    --preset "${PROFILED_VIDEO_PRESET:-slow}" \
    --dpi "${PROFILED_VIDEO_DPI:-180}" \
    --electron-log-limits="${PROFILED_VIDEO_ELECTRON_LOG_LIMITS:--12,2}" \
    --positive-ion-log-limits="${PROFILED_VIDEO_POSITIVE_ION_LOG_LIMITS:--9,6.2}" \
    --field-limits-kvpm="${PROFILED_VIDEO_FIELD_LIMITS_KVPM:-0,81}" \
    --field-fraction-limits="${PROFILED_VIDEO_FIELD_FRACTION_LIMITS:-0.9995,1.0005}" \
    --field-delta-percent-limits="${PROFILED_VIDEO_FIELD_DELTA_PERCENT_LIMITS:--0.05,0.05}"

"${RENDER_PYTHON_BIN}" scripts/run_gourbin_post_avalanche_fluid_continuation.py \
    --handoff-state-dir "${CAPTURE_OUT}/fluid_continuation_handoff" \
    --output-dir "${CONTINUATION_OUT}" \
    --density-profile EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv \
    --final-time-s "${PROFILED_CONTINUATION_FINAL_TIME_S:-1.0e-3}" \
    --frames "${PROFILED_CONTINUATION_FRAMES:-240}" \
    --time-spacing "${PROFILED_CONTINUATION_TIME_SPACING:-log}" \
    --field-mode "${PROFILED_CONTINUATION_FIELD_MODE:-conductivity_cloud}" \
    --ion-mobility-model "${PROFILED_ION_MOBILITY_MODEL:-reduced_stp_density_scaled}" \
    --positive-ion-reduced-mobility-stp-m2-per-vs "${PROFILED_POS_ION_K0:-1.4e-4}" \
    --negative-ion-reduced-mobility-stp-m2-per-vs "${PROFILED_NEG_ION_K0:-1.9e-4}" \
    --density-ratio-floor "${PROFILED_ION_DENSITY_RATIO_FLOOR:-0.05}" \
    --max-fluid-dt-s "${PROFILED_CONTINUATION_MAX_DT_S:-1.0e-6}" \
    --cfl "${PROFILED_CONTINUATION_CFL:-0.5}"

"${RENDER_PYTHON_BIN}" scripts/render_gourbin_profiled_video.py "${CONTINUATION_OUT}" \
    --output-dir "${CONTINUATION_OUT}/rendered_video" \
    --no-compact-npz \
    --r-max-display-m "${PROFILED_VIDEO_R_MAX_DISPLAY_M:-300}" \
    --electron-smooth-sigma "${PROFILED_VIDEO_ELECTRON_SMOOTH_SIGMA:-0.7}" \
    --field-smooth-sigma "${PROFILED_VIDEO_FIELD_SMOOTH_SIGMA:-0.3}" \
    --field-panel "${PROFILED_VIDEO_FIELD_PANEL:-all}" \
    --crf "${PROFILED_VIDEO_CRF:-14}" \
    --preset "${PROFILED_VIDEO_PRESET:-slow}" \
    --dpi "${PROFILED_VIDEO_DPI:-180}" \
    --electron-log-limits="${PROFILED_VIDEO_ELECTRON_LOG_LIMITS:--12,2}" \
    --positive-ion-log-limits="${PROFILED_VIDEO_POSITIVE_ION_LOG_LIMITS:--9,6.2}" \
    --field-limits-kvpm="${PROFILED_VIDEO_FIELD_LIMITS_KVPM:-0,81}" \
    --field-fraction-limits="${PROFILED_VIDEO_FIELD_FRACTION_LIMITS:-0.9995,1.0005}" \
    --field-delta-percent-limits="${PROFILED_VIDEO_FIELD_DELTA_PERCENT_LIMITS:--0.05,0.05}"

for panel in absE Efraction EdeltaPct; do
    early="${CAPTURE_OUT}/rendered_video/profiled_rrea_0_to_handoff_r300_${panel}_24fps.mp4"
    late="${CONTINUATION_OUT}/rendered_video/profiled_rrea_handoff_to_1ms_r300_${panel}_24fps.mp4"
    combined="${OUT}/profiled_rrea_0_to_1ms_r300_${panel}_24fps.mp4"
    if [[ -s "${early}" && -s "${late}" ]]; then
        concat_list="${OUT}/concat_${panel}.txt"
        printf "file '%s'\nfile '%s'\n" "${early}" "${late}" > "${concat_list}"
        ffmpeg -y -loglevel warning -f concat -safe 0 -i "${concat_list}" -c copy "${combined}"
    fi
done

rm -f "${CAPTURE_OUT}/gourbin_video/video_frames.bin"
rm -f "${CONTINUATION_OUT}/profiled_video_frames_compact.npz"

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
ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_ion_continuation_video_latest"
du -sh "${PERMANENT_OUT}" || true
find "${PERMANENT_OUT}" -type f | wc -l || true
date
echo "profiled ion continuation video scratch output: ${OUT}"
echo "profiled ion continuation video staged output: ${PERMANENT_OUT}"
