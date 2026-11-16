#!/usr/bin/env bash
#SBATCH --job-name=g_prof_vid
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --mem=96G
#SBATCH --time=48:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_vid_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_vid_%j.err

# Canonical OLIVIA schema-6 production capture on one node. Script arguments
# are passed verbatim to scripts/run_rrea_profiled_video_capture.py (which owns
# every default and check); this job adds only the Slurm layout and the
# output and checkpoint locations. Rendering is the separate
# slurm_rrea_profiled_video_render.sbatch job.

set -euo pipefail
# C&D campaign plans use an explicit sbatch export list.  Re-export that
# already-sanitized job environment to the nested srun launched by the Python
# driver (Slurm otherwise may retain the sbatch export restriction).
export SLURM_EXPORT_ENV=ALL

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a

export OMP_DYNAMIC="${OMP_DYNAMIC:-false}"
export OMP_PLACES="${OMP_PLACES:-cores}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-close}"

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
PYTHON_BIN="${PYTHON_BIN:-/cluster/projects/nn9526k/dsarria/miniconda3/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

# The run directory is persistent project storage: a killed or timed-out job
# leaves its checkpoints and append-only streams where a restart needs them.
OUT="${PROFILED_VIDEO_SCRATCH_OUT:-${REMOTE_ROOT}/runs/profiled_video_schema6_${SLURM_JOB_ID:-manual}}"
CAPTURE_OUT="${OUT}/capture"
# One owner for every submit path: a fresh job (--overwrite-output below) never
# wipes a recorded capture, finished or still running.
if [[ -e "${CAPTURE_OUT}/command.json" && " $* " != *" --restart-checkpoint"* ]]; then
    echo "refusing to overwrite the recorded capture ${CAPTURE_OUT};" \
         "pass --restart-checkpoint auto to continue it" >&2
    exit 2
fi
mkdir -p "${CAPTURE_OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "PYTHON_BIN=${PYTHON_BIN}"
echo "OUT=${OUT}"
echo "SOURCE_COMMIT=$(cat CODEX_SOURCE_COMMIT 2>/dev/null || echo unknown)"
echo "ranks=${SLURM_NTASKS:-?} cpus_per_rank=${SLURM_CPUS_PER_TASK:-?}"

# A restart (--restart-checkpoint auto|<chk path>) resumes the SAME
# run dir: pass PROFILED_VIDEO_SCRATCH_OUT. The driver trims the capture to the
# checkpoint step; the engine checks format, state and mesh.
CAPTURE_ARGS=(
    scripts/run_rrea_profiled_video_capture.py
    --output-dir "${CAPTURE_OUT}"
    --run-root "${OUT}"
    --checkpoint-prefix "${OUT}/chk"
    --launcher srun
    --ranks "${SLURM_NTASKS}"
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-1}"
    # AMReX stays globally serial; --transport-omp-threads scopes the rest.
    --omp-threads 1
)
if [[ " $* " != *" --restart-checkpoint"* ]]; then
    CAPTURE_ARGS+=(--overwrite-output)
fi
CAPTURE_ARGS+=("$@")

"${PYTHON_BIN}" "${CAPTURE_ARGS[@]}"
du -sh "${OUT}" || true
date
