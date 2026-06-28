#!/usr/bin/env bash
#SBATCH --job-name=g_vid_render_smoke
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_vid_render_smoke_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_vid_render_smoke_%j.err

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load matplotlib/3.10.3-gfbf-2025a
module load FFmpeg/7.0.2-GCCcore-13.3.0

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${SCRATCH_BASE}/profiled_video_render_smoke_${SLURM_JOB_ID:-manual}"
PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_video_render_smoke_${SLURM_JOB_ID:-manual}"
mkdir -p "${OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

stage_smoke_outputs() {
    local status=$?
    mkdir -p "${PERMANENT_OUT}"
    if [[ -d "${OUT}" ]]; then
        rsync -a --prune-empty-dirs \
            --include='*/' \
            --include='*.json' \
            --include='*.mp4' \
            --include='*.png' \
            --exclude='*.bin' \
            --exclude='*.npz' \
            --exclude='*' \
            "${OUT}/" "${PERMANENT_OUT}/" || true
    fi
    printf '%s\n' "${OUT}" > "${PERMANENT_OUT}/scratch_output_path.txt"
    printf '%s\n' "${status}" > "${PERMANENT_OUT}/job_exit_status.txt"
    exit "${status}"
}
trap stage_smoke_outputs EXIT

echo "Render smoke job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "OUT=${OUT}"
which python3
which ffmpeg

python3 -m py_compile \
    scripts/render_gourbin_profiled_video.py \
    scripts/smoke_gourbin_profiled_video_render.py

python3 scripts/smoke_gourbin_profiled_video_render.py \
    --output-dir "${OUT}"

test -s "${OUT}/synthetic_video_smoke_summary.json"
test -s "${OUT}/rendered_video/profiled_rrea_0_1us_r300_absE_4fps.mp4"
test -s "${OUT}/rendered_video/profiled_rrea_0_1us_r300_Efraction_4fps.mp4"
find "${OUT}/rendered_video" -type f | sort
date
