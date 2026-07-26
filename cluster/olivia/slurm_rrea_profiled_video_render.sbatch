#!/usr/bin/env bash
#SBATCH --job-name=g_vid_render
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_vid_render_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_vid_render_%j.err

# Production OLIVIA-side render+encode of a profiled-video capture directory.
# Frames never leave the cluster; only the resulting .mp4 files are downloaded.
#
# SUBMITTED BY HAND, not by any script.  Nothing in the repository references
# this file, so a reference search will call it orphaned -- it is not.  Slurm
# accounting shows g_vid_render completing repeatedly (eight runs 2026-07-18 to
# 2026-07-20, 8-15 min each), plus g_vid_render_smoke.  Do not delete it on the
# strength of a grep.
#   RENDER_INPUT_DIR   capture dir containing rrea_video/ (required)
#   RENDER_OUTPUT_DIR  output dir (default: <input>/rendered_video)
#   RENDER_EXTRA_ARGS  extra render_rrea_profiled_video.py args (optional)

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load matplotlib/3.10.3-gfbf-2025a
module load FFmpeg/7.0.2-GCCcore-13.3.0

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
: "${RENDER_INPUT_DIR:?set RENDER_INPUT_DIR to the capture directory}"
RENDER_OUTPUT_DIR="${RENDER_OUTPUT_DIR:-${RENDER_INPUT_DIR}/rendered_video}"
cd "${REPO_ROOT}"

echo "Render job ${SLURM_JOB_ID:-manual} on $(hostname)"
echo "RENDER_INPUT_DIR=${RENDER_INPUT_DIR}"
echo "RENDER_OUTPUT_DIR=${RENDER_OUTPUT_DIR}"
which python3
which ffmpeg

# shellcheck disable=SC2086
python3 scripts/render_rrea_profiled_video.py "${RENDER_INPUT_DIR}" \
    --output-dir "${RENDER_OUTPUT_DIR}" \
    --no-compact-npz \
    --jobs "${SLURM_CPUS_PER_TASK:-4}" \
    ${RENDER_EXTRA_ARGS:-}

find "${RENDER_OUTPUT_DIR}" -name '*.mp4' -size +0 | sort
date
