#!/usr/bin/env bash
# Submit a chained multi-leg profiled video capture on OLIVIA.
#
#   python scripts/olivia.py script cluster/olivia/submit_profiled_video_chain.sh \
#       RUN_TAG=e125_1ms_v5 \
#       RREA_WARPX_EXE=/...approved build.../warpx.rz.MPI.OMP.DP.PDP.EB \
#       PROFILED_INTERACTION_MANIFEST_SHA256=<frozen schema-6 sha> \
#       PROFILED_VIDEO_E0_KV_PER_M=125 [KEY=VALUE ...]
#
# Every KEY=VALUE argument is exported into the capture sbatch environment;
# slurm_rrea_profiled_video_capture.sbatch documents the full interface.
# Chain shape: leg 1 runs fresh, legs 2..LEGS (default 4) are submitted with
# afterany dependencies and PROFILED_VIDEO_RESTART_FROM=auto, all sharing one
# project-filesystem run dir (localscratch dies with each leg and the raw
# frame stream is only staged in the final archive). Legs queued after the
# run reaches stop_time drain as verified no-ops.
set -euo pipefail
BASE=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke
REPO="${BASE}/repo_amrex_latest"

for kv in "$@"; do
    case "${kv}" in
        [A-Za-z_]*=*) export "${kv?}" ;;
        *) echo "arguments must be KEY=VALUE (got: ${kv})" >&2; exit 2 ;;
    esac
done

# RUN_PROFILE=<name> loads the named profile from config/rrea_defaults.json
# (the single source, run_profiles section).  Explicitly passed KEY=VALUE
# arguments win over the profile; the profile wins over the driver-side
# json defaults.
if [ -n "${RUN_PROFILE:-}" ]; then
    command -v python3 >/dev/null || { echo "RUN_PROFILE requires python3 on the login node" >&2; exit 2; }
    eval "$(python3 - "${RUN_PROFILE}" "${REPO}/config/rrea_defaults.json" <<'PY'
import json
import os
import sys

name, config_path = sys.argv[1], sys.argv[2]
profiles = json.load(open(config_path))["run_profiles"]
if name not in profiles:
    sys.exit(f"unknown RUN_PROFILE {name!r}; known: {sorted(profiles)}")
env_map = {
    "e0_kv_per_m": "PROFILED_VIDEO_E0_KV_PER_M",
    "stop_time_s": "PROFILED_VIDEO_STOP_TIME_S",
    "dt_s": "PROFILED_VIDEO_DT_S",
    "early_stop_s": "PROFILED_VIDEO_EARLY_STOP_S",
    "domain_radius_m": "PROFILED_VIDEO_DOMAIN_RADIUS_M",
    "n_cell_r": "PROFILED_VIDEO_N_CELL_R",
    "n_cell_z": "PROFILED_VIDEO_N_CELL_Z",
    "injected_real_electrons": "PROFILED_VIDEO_INJECTED_REAL_ELECTRONS",
    "checkpoint_interval": "PROFILED_VIDEO_CHECKPOINT_INT",
    "legs": "LEGS",
    "leg_walltime": "LEG_WALLTIME",
    "leg_ntasks": "LEG_NTASKS",
}
for key, value in profiles[name].items():
    if key.startswith("_"):
        continue
    var = env_map[key]  # KeyError = unmapped profile key: fail loud
    if os.environ.get(var) is None:
        print(f'export {var}="{value}"')
        print(f'echo "profile {name}: {var}={value}"')
PY
)"
fi

: "${RUN_TAG:?RUN_TAG=<unique run tag> is required}"
: "${RREA_WARPX_EXE:?RREA_WARPX_EXE must name the approved engine build}"
: "${PROFILED_VIDEO_E0_KV_PER_M:?E0 has no production default}"
: "${PROFILED_INTERACTION_MANIFEST_SHA256:?pin the frozen schema-6 manifest}"
export PROFILED_INTERACTION_MANIFEST="${PROFILED_INTERACTION_MANIFEST:-${REPO}/rrea_transport_tables/schema6/production/manifest.json}"
LEGS="${LEGS:-4}"
LEG_WALLTIME="${LEG_WALLTIME:-48:00:00}"
LEG_NTASKS="${LEG_NTASKS:-64}"

echo "=== quota before submission ==="
env -u PYTHONPATH -u PYTHONHOME cost -p nn9526k 2>/dev/null || true
echo "repo copy at commit: $(cat "${REPO}/CODEX_SOURCE_COMMIT")"
test -x "${RREA_WARPX_EXE}"
test -s "${PROFILED_INTERACTION_MANIFEST}"

RUN_DIR="${BASE}/runs/scratch_${RUN_TAG}"
if [ -e "${RUN_DIR}" ]; then
    echo "refusing to reuse existing run dir: ${RUN_DIR}" >&2
    exit 2
fi
export PROFILED_VIDEO_SCRATCH_OUT="${RUN_DIR}"

SBATCH_FILE="${REPO}/cluster/olivia/slurm_rrea_profiled_video_capture.sbatch"
COMMON=(--ntasks="${LEG_NTASKS}" --cpus-per-task=1 --nodes=1 --mem=96G
        --time="${LEG_WALLTIME}" --job-name="${RUN_TAG}" --export=ALL)

PREV=$(sbatch --parsable "${COMMON[@]}" "${SBATCH_FILE}")
echo "leg1=${PREV}"
export PROFILED_VIDEO_RESTART_FROM=auto
for (( leg=2; leg<=LEGS; leg++ )); do
    PREV=$(sbatch --parsable "${COMMON[@]}" \
        --dependency=afterany:"${PREV}" "${SBATCH_FILE}")
    echo "leg${leg}=${PREV}"
done
squeue -u dsarria --format='%.10i %.14j %.8T %.20E'
