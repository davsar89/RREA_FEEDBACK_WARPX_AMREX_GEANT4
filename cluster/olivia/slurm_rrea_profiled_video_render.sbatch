#!/usr/bin/env bash
#SBATCH --job-name=g_vid_render
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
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
#
# ALWAYS PASS --mem; the 24G here is a floor, not a fit.  Billing PE =
# max(cores, mem_GB/2.91), so at 24G this job bills 8.25 PE for 4 allocated
# cores -- memory is the cost, not CPU.  Measured MaxRSS spans 4.6G to 99G and
# tracks frame count (322-frame preview: 25.1G; a full late-window render: 73G
# and 99G), and 24G has already produced one OUT_OF_MEMORY.  Size it from the
# capture's rrea_video/video_frame_metadata.csv row count at roughly 78 MB per
# frame plus ~2G base: a 153-frame preview fits in 16G (5.50 PE, a third
# cheaper), a final render needs 96G+.
# --time=02:00:00 is sized from history and grows with the capture: render
# time tracks frame count, and the v14 preview at 1164 frames took 54m12s --
# a 60-min wall was one leg's worth of frames from killing a render at the
# encode step.  2 h is ~2.2x that worst case, covers the ~1700-frame final,
# and is exactly the devel-QoS MaxWall, so the queue-jump path below still
# works unmodified.  Walltime does not affect billing (Slurm bills elapsed)
# -- it only buys scheduling latency.
#
# When a big capture job is hogging the account's fair share, a render can sit
# at Reason=Priority with no backfill slot at all.  Submit with
# `sbatch --qos=devel` (verified allowed for nn9526k) to jump the queue: QoS
# priority 10000, MaxWall 02:00:00, MaxTRES billing=1152, at most 2 running
# devel jobs per user -- the 2 h wall above sits exactly at MaxWall, so devel
# accepts this file as-is.  DenyOnLimit means exceeding a limit
# rejects the job outright rather than holding it.  An already-queued job can
# be switched in place with `scontrol update jobid=<id> qos=devel`; that resets
# TimeLimit to the QoS maximum, so re-set --time afterwards or lose backfill.
#
# The optical strip's cloudscat transport (~15 min per uncached case) is
# derived by the renderer: ON when the capture is complete (final render),
# OFF for a mid-run preview snapshot.  Force it with
#   RENDER_EXTRA_ARGS=--cloud-scattering   (or --no-cloud-scattering)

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

# The top strip's slab lightcurve comes from photon/electron_band_series.csv,
# which is NOT written by the capture -- it is reduced from the frame stream by
# the script below.  Rendering does not refresh it, so on a live capture it goes
# stale silently: v14's series sat at t=62 us while three later renders drew
# radio and optical strips (both from rrea_reduced.csv) out to t=110 us, and the
# only visible symptom was the top strip ending early.  Re-reduce every render,
# on the host that owns the frames.  It is cheap next to the render -- one thin
# slab of mesh rows per frame against every array of every frame.
python3 scripts/extract_rrea_band_series.py "${RENDER_INPUT_DIR}"

# shellcheck disable=SC2086
python3 scripts/render_rrea_profiled_video.py "${RENDER_INPUT_DIR}" \
    --output-dir "${RENDER_OUTPUT_DIR}" \
    --jobs "${SLURM_CPUS_PER_TASK:-4}" \
    ${RENDER_EXTRA_ARGS:-}

find "${RENDER_OUTPUT_DIR}" -name '*.mp4' -size +0 | sort
date
