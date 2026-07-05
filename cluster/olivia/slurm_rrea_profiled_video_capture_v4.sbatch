#!/usr/bin/env bash
#SBATCH --job-name=g_prof_vid_v4
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --time=48:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_vid_v4_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_vid_v4_%j.err

# Profiled video capture on OLIVIA (current full-transport physics).
#
# MEASURED PRODUCTION LAYOUT (2026-07-04, docs/OLIVIA_MPI_THREAD_SCALING_2026_07.md):
#   32 MPI ranks x 1 OMP thread, amr.max_grid_size=64, one node (32 cores).
#   These are the DEFAULTS below -- submit with plain `sbatch <this file>`.
#   OpenMP threads add nothing (the RREA interaction loop is single-threaded
#   per rank); >32 cores buys <=3% wall time. Do NOT raise --cpus-per-task.
#
# Differences from the legacy slurm_rrea_profiled_ion_continuation_video.sbatch:
#   - defaults to the v4 full-transport manifest (fixed physics), not v3;
#   - does NOT render on OLIVIA by default (rendering/encoding is done
#     locally from the raw frames; set PROFILED_VIDEO_REMOTE_RENDER=1 for an
#     optional remote preview render);
#   - NEVER deletes video_frames.bin: the raw frame stream plus all metadata
#     is packed into a zstd tar in the permanent output directory so the
#     video can be re-rendered later (nicer aesthetics) without rerunning
#     the simulation;
#   - env-tunable ranks/grid/frames so the same file serves the CPU-scaling
#     probes and the 0-100 us production run.
#
# Scaling-probe example (10 us, minimal frames, default 32x1/mgs64 layout):
#   PROFILED_VIDEO_STOP_TIME_S=1e-5 PROFILED_VIDEO_EARLY_FRAMES=8 \
#   PROFILED_VIDEO_LATE_FRAMES=8 \
#   sbatch --time=02:00:00 --parsable \
#     cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch
#
# Production example (E0 from the probe verdict, checkpoints every 4000 steps):
#   PROFILED_VIDEO_E0_KV_PER_M=90 PROFILED_VIDEO_CHECKPOINT_INT=4000 \
#   sbatch --time=<forecast+30%> --parsable \
#     cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch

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

PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_video_v4_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${PROFILED_VIDEO_SCRATCH_OUT:-${SCRATCH_BASE}/profiled_video_v4_${SLURM_JOB_ID:-manual}}"
CAPTURE_OUT="${OUT}/capture"
mkdir -p "${CAPTURE_OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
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
            --exclude='rrea_diag/***' \
            --exclude='chk*/***' \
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
echo "SOURCE_COMMIT=$(cat CODEX_SOURCE_COMMIT 2>/dev/null || echo unknown)"
echo "ranks=${SLURM_NTASKS:-?} cpus_per_rank=${SLURM_CPUS_PER_TASK:-?}"
echo "Reminder: run OLIVIA cost and dusage before submitting this job."

MANIFEST="${PROFILED_INTERACTION_MANIFEST:-rrea_transport_tables/manifest.json}"

test -x "${WARPX_EXE}"
test -s EFIELD_profile/digitized_efield_profile.csv
test -s EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
test -s "${MANIFEST}"

"${PYTHON_BIN}" -m py_compile \
    scripts/rrea_profiled_atmosphere.py \
    scripts/run_rrea_profiled_video_capture.py

CAPTURE_ARGS=(
    scripts/run_rrea_profiled_video_capture.py
    --warpx-exe "${WARPX_EXE}"
    --output-dir "${CAPTURE_OUT}"
    --manifest "${MANIFEST}"
    --launcher srun
    --ranks "${SLURM_NTASKS:-32}"
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-1}"
    # custom mode: explicit real-electron weight and closure choice, matching
    # the previous local 100 us shakedown (1e14 real seed electrons, closure
    # off) so screening/ion dynamics are visible in the video.
    --video-mode custom
    --cloud-current-closure "${PROFILED_VIDEO_CLOUD_CURRENT_CLOSURE:-0}"
    --e0-peak-kv-per-m "${PROFILED_VIDEO_E0_KV_PER_M:-85.0}"
    --macro-count "${PROFILED_VIDEO_MACRO_COUNT:-10000}"
    --injected-real-electrons "${PROFILED_VIDEO_INJECTED_REAL_ELECTRONS:-1e14}"
    --n-cell-r "${PROFILED_VIDEO_N_CELL_R:-240}"
    --n-cell-z "${PROFILED_VIDEO_N_CELL_Z:-1000}"
    --video-nr "${PROFILED_VIDEO_NR:-600}"
    --video-nz "${PROFILED_VIDEO_NZ:-1000}"
    --video-r-min-m "${PROFILED_VIDEO_R_MIN_M:-0}"
    --video-r-max-m "${PROFILED_VIDEO_R_MAX_M:-600}"
    --video-z-min-m "${PROFILED_VIDEO_Z_MIN_M:-0}"
    --video-z-max-m "${PROFILED_VIDEO_Z_MAX_M:-7000}"
    --energy-threshold-eV "${PROFILED_VIDEO_ENERGY_THRESHOLD_EV:-1.0e6}"
    --dt-s "${PROFILED_VIDEO_DT_S:-2.5e-9}"
    --stop-time-s "${PROFILED_VIDEO_STOP_TIME_S:-1.0e-4}"
    --early-stop-s "${PROFILED_VIDEO_EARLY_STOP_S:-1.0e-6}"
    --diag-interval "${PROFILED_VIDEO_DIAG_INTERVAL:-50}"
    --seed-time-window-s "${PROFILED_VIDEO_SEED_TIME_WINDOW_S:-0}"
    --native-ion-drift
    --ion-mobility-model "${PROFILED_ION_MOBILITY_MODEL:-reduced_stp_density_scaled}"
    --positive-ion-reduced-mobility-stp-m2-per-vs "${PROFILED_POS_ION_K0:-1.4e-4}"
    --negative-ion-reduced-mobility-stp-m2-per-vs "${PROFILED_NEG_ION_K0:-1.9e-4}"
    --ion-mobility-density-ratio-floor "${PROFILED_ION_DENSITY_RATIO_FLOOR:-0.05}"
    --ion-drift-cfl "${PROFILED_ION_DRIFT_CFL:-0.5}"
    --early-frames "${PROFILED_VIDEO_EARLY_FRAMES:-240}"
    --late-frames "${PROFILED_VIDEO_LATE_FRAMES:-360}"
)

# Warp-aware capture: extra frames paced by the cinematic playback schedule
# (same spec format as the renderer's --warp-spec) so the time-warped render
# interpolates only across tiny gaps.
if [[ -n "${PROFILED_VIDEO_WARP_CAPTURE_SPEC:-}" ]]; then
    CAPTURE_ARGS+=(--warp-capture-spec "${PROFILED_VIDEO_WARP_CAPTURE_SPEC}")
    CAPTURE_ARGS+=(--warp-capture-fps "${PROFILED_VIDEO_WARP_CAPTURE_FPS:-12}")
fi
# Rank scaling: 240x1000 cells split into only ~16 boxes at the AMReX default
# max_grid_size=128, capping MPI scaling at 16 ranks. Default here is 64 so
# the 32-rank production layout is fully fed (32 for >=64 ranks).
CAPTURE_ARGS+=(--extra-warpx-arg "amr.max_grid_size=${PROFILED_VIDEO_MAX_GRID_SIZE:-64}")
# Particle load balancing (the avalanche concentrates in the seed channel).
if [[ -n "${PROFILED_VIDEO_LOAD_BALANCE_INTERVALS:-}" ]]; then
    CAPTURE_ARGS+=(--extra-warpx-arg "algo.load_balance_intervals=${PROFILED_VIDEO_LOAD_BALANCE_INTERVALS}")
fi
# WarpX checkpoints for multi-day safety (restart leg: amr.restart <chk dir>;
# the RREA state restores through the checkpoint diagnostic and the run
# aborts on manifest-SHA mismatch, so restart must use the same build+tables).
if [[ -n "${PROFILED_VIDEO_CHECKPOINT_INT:-}" ]]; then
    CAPTURE_ARGS+=(
        --extra-warpx-arg "diagnostics.diags_names=diag0"
        --extra-warpx-arg "diag1"
        --extra-warpx-arg "chk"
        --extra-warpx-arg "chk.format=checkpoint"
        --extra-warpx-arg "chk.diag_type=Full"
        --extra-warpx-arg "chk.intervals=${PROFILED_VIDEO_CHECKPOINT_INT}"
        --extra-warpx-arg "chk.file_prefix=${OUT}/chk"
    )
fi
if [[ -n "${PROFILED_VIDEO_EXTRA_WARPX_ARGS:-}" ]]; then
    for extra in ${PROFILED_VIDEO_EXTRA_WARPX_ARGS}; do
        CAPTURE_ARGS+=(--extra-warpx-arg "${extra}")
    done
fi

"${PYTHON_BIN}" "${CAPTURE_ARGS[@]}"

test -s "${CAPTURE_OUT}/rrea_video/video_frames.bin"
test -s "${CAPTURE_OUT}/rrea_video/video_frame_metadata.csv"
test -s "${CAPTURE_OUT}/profiled_video_capture_summary.json"

# Optional remote preview render (default OFF: rendering/encoding is local).
if [[ "${PROFILED_VIDEO_REMOTE_RENDER:-0}" == "1" ]]; then
    module load matplotlib/3.10.3-gfbf-2025a
    module load FFmpeg/7.0.2-GCCcore-13.3.0
    RENDER_PYTHON_BIN="${RENDER_PYTHON_BIN:-$(command -v python3)}"
    "${RENDER_PYTHON_BIN}" scripts/render_rrea_profiled_video.py "${CAPTURE_OUT}" \
        --output-dir "${CAPTURE_OUT}/rendered_video" \
        --no-compact-npz \
        --r-max-display-m "${PROFILED_VIDEO_R_MAX_DISPLAY_M:-600}" \
        --dpi "${PROFILED_VIDEO_DPI:-120}" \
        --crf "${PROFILED_VIDEO_CRF:-20}" \
        --preset "${PROFILED_VIDEO_PRESET:-medium}" || echo "remote preview render failed (non-fatal)"
fi

# Archive the COMPLETE re-render inputs (raw frame stream + all metadata +
# compact evidence) straight into permanent storage. This is the product that
# gets downloaded and also the on-cluster archival copy; it must never be
# deleted by cleanup scripts. Excludes only per-step rrea_diag trees and
# checkpoints.
ARCHIVE="${PERMANENT_OUT}/video_capture_${SLURM_JOB_ID:-manual}.tar"
if command -v zstd >/dev/null 2>&1; then
    ARCHIVE="${ARCHIVE}.zst"
    tar -C "${OUT}" \
        --exclude='rrea_diag' \
        --exclude='chk*' \
        --exclude='diags' \
        -I 'zstd -T0 -8' -cf "${ARCHIVE}" capture
else
    ARCHIVE="${ARCHIVE}.gz"
    tar -C "${OUT}" \
        --exclude='rrea_diag' \
        --exclude='chk*' \
        --exclude='diags' \
        -czf "${ARCHIVE}" capture
fi
sha256sum "${ARCHIVE}" | tee "${ARCHIVE}.sha256"
du -h "${ARCHIVE}"

ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_video_v4_latest"
du -sh "${PERMANENT_OUT}" || true
find "${PERMANENT_OUT}" -type f | wc -l || true
date
echo "profiled v4 video scratch output: ${OUT}"
echo "profiled v4 video staged output: ${PERMANENT_OUT}"
echo "re-render archive: ${ARCHIVE}"
