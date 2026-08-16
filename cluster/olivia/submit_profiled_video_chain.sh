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
# Chain shape: leg 1 runs fresh (or is an existing job named by CHAIN_AFTER),
# legs 2..LEGS (default 4) are submitted with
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
    # Capture-then-eval: a command substitution inside `eval "$(...)"` does
    # NOT propagate its exit status even under `set -e`, so a failed profile
    # resolution would silently drop every export and submit 4x48h legs at
    # capture defaults.  Fail closed instead.
    PROFILE_EXPORTS="$(python3 - "${RUN_PROFILE}" "${REPO}/config/rrea_defaults.json" <<'PY'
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
    "domain_radius_m": "PROFILED_VIDEO_DOMAIN_RADIUS_M",
    "n_cell_r": "PROFILED_VIDEO_N_CELL_R",
    "n_cell_z": "PROFILED_VIDEO_N_CELL_Z",
    "injected_real_electrons": "PROFILED_VIDEO_INJECTED_REAL_ELECTRONS",
    "checkpoint_interval": "PROFILED_VIDEO_CHECKPOINT_INT",
    "legs": "LEGS",
    "leg_walltime": "LEG_WALLTIME",
    "leg_ntasks": "LEG_NTASKS",
    "leg_qos": "LEG_QOS",
}
for key, value in profiles[name].items():
    if key.startswith("_"):
        continue
    var = env_map[key]  # KeyError = unmapped profile key: fail loud
    if os.environ.get(var) is None:
        print(f'export {var}="{value}"')
        print(f'echo "profile {name}: {var}={value}"')
PY
)" || { echo "RUN_PROFILE=${RUN_PROFILE} resolution FAILED; refusing to submit" >&2; exit 2; }
    eval "${PROFILE_EXPORTS}"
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
# Reuse is refused by default so a fresh run can never silently append to an
# old one.  An explicit PROFILED_VIDEO_RESTART_FROM=auto is the operator saying
# "continue this one" -- the supported way to resume a walltime-limited capture
# in a later submission.  The driver still authenticates the checkpoint and the
# immutable attempt provenance before appending.
if [ -e "${RUN_DIR}" ] && [ "${PROFILED_VIDEO_RESTART_FROM:-}" != "auto" ]; then
    echo "refusing to reuse existing run dir: ${RUN_DIR}" >&2
    echo "  to continue it, pass PROFILED_VIDEO_RESTART_FROM=auto" >&2
    exit 2
fi
export PROFILED_VIDEO_SCRATCH_OUT="${RUN_DIR}"

SBATCH_FILE="${REPO}/cluster/olivia/slurm_rrea_profiled_video_capture.sbatch"
# --mem is MEASURED, not guessed: v14 legs 1707688/1708431/1709457 each used
# 21.4 GiB summed over all 32 ranks (TRESUsageInTot) plus 1.7 GiB in the batch
# step, ~23 GiB against the 96G this used to ask -- a 4x over-request, so it
# was cut to 32G.  RAISED BACK TO 64G 2026-08-07 because usage was climbing:
# legs 1721891/1736518/1741917 walked 21.4 -> 28.5 -> 34.4 GiB and 1741917 ran
# 2.4 GiB OVER its 32G ask (this cluster did not hard-kill it; do not rely on
# that).  The "+6 GiB/leg forever" extrapolation that justified 64G is now
# FALSIFIED by the same measurement, re-run 2026-08-12 over every leg: usage
# PEAKED at 34.4 GiB near the population peak and has fallen back with the
# quench -- 32.2, 26.1, 24.7, 20.9, 21.7, 25.4 GiB on the six legs since, plus
# ~2 GiB in the batch step.  64G is now ~2.5x headroom, not a tight fit.
# Billing: PE = max(cores, mem_GB/2.91) on a 740 GiB / 256 core node, so the
# ask is FREE only while it stays under cores*2.91 GB -- 93G at 32 ranks, 186G
# at 64.  Below 32 ranks that ceiling bites: at 16 ranks anything over ~46G
# bills for memory instead of cores (64G would cost 22 PE for 16 cores' work),
# which is why LEG_MEM exists and why a narrow leg must set it.
COMMON=(--ntasks="${LEG_NTASKS}" --cpus-per-task=1 --nodes=1 --mem="${LEG_MEM:-64G}"
        --time="${LEG_WALLTIME}" --job-name="${RUN_TAG}" --export=ALL)
# LEG_QOS=devel jumps the queue when the normal QoS is stuck behind a full
# partition: devel scores 20000 against the nn9526k QoS's 19040, above every
# ordinary pending job.  It is capped at MaxWall 02:00:00 and MaxJobsPU 2 with
# DenyOnLimit, so LEG_WALLTIME must be <= 2 h or sbatch REJECTS the submission
# outright.  Only usable because checkpoints land every 0.1 us; at the old
# 5 us cadence a 2 h leg died before its first checkpoint and banked nothing.
# Pair it with LEGS=1 and resubmit by hand -- do not queue a devel chain.
if [ -n "${LEG_QOS:-}" ]; then
    COMMON+=(--qos="${LEG_QOS}")
fi

# CHAIN_AFTER=<jobid> chains onto a leg that is ALREADY queued or running
# instead of submitting a fresh leg 1, so LEGS counts the whole chain including
# that one.  This is how the boundary resubmission is moved OFF the operator's
# machine and into Slurm: a watch process that lives on a laptop dies with the
# laptop's network or its reboot, and twice did, idling the run for hours.  An
# afterany chain has no such dependency.  Legs queued past stop_time drain as
# verified no-ops, so over-queueing the tail is the safe direction to err.
if [ -n "${CHAIN_AFTER:-}" ]; then
    squeue -j "${CHAIN_AFTER}" -h -o "%i" | grep -qx "${CHAIN_AFTER}" || {
        echo "CHAIN_AFTER=${CHAIN_AFTER} is not queued or running; refusing" >&2
        exit 2
    }
    PREV="${CHAIN_AFTER}"
    echo "leg1=${PREV} (pre-existing, chaining onto it)"
else
    PREV=$(sbatch --parsable "${COMMON[@]}" "${SBATCH_FILE}")
    echo "leg1=${PREV}"
fi
export PROFILED_VIDEO_RESTART_FROM=auto
for (( leg=2; leg<=LEGS; leg++ )); do
    PREV=$(sbatch --parsable "${COMMON[@]}" \
        --dependency=afterany:"${PREV}" "${SBATCH_FILE}")
    echo "leg${leg}=${PREV}"
done
squeue -u dsarria --format='%.10i %.14j %.8T %.20E'
