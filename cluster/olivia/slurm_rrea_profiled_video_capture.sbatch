#!/usr/bin/env bash
#SBATCH --job-name=g_prof_vid_v3
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=96G
#SBATCH --time=48:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_vid_v3_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_prof_vid_v3_%j.err

# Canonical OLIVIA schema-6 production capture. The executable, promoted
# manifest, manifest SHA, and E0 are explicit required inputs. Rendering is
# local by default; raw video-v3 data and compact diagnostics are preserved.
# Use one node only.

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
case "${PROFILED_VIDEO_TRANSPORT_PHASE_TRACE:-0}" in
    0) unset RREA_TRANSPORT_PHASE_TRACE ;;
    1) export RREA_TRANSPORT_PHASE_TRACE=1 ;;
    *)
        echo "PROFILED_VIDEO_TRANSPORT_PHASE_TRACE must be 0 or 1." >&2
        exit 2
        ;;
esac

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
if [[ -z "${RREA_WARPX_EXE:-}" ]]; then
    echo "RREA_WARPX_EXE must name the approved schema-6 build." >&2
    exit 2
fi
if [[ -z "${PROFILED_INTERACTION_MANIFEST_SHA256:-}" ]]; then
    echo "PROFILED_INTERACTION_MANIFEST_SHA256 must pin the approved schema-6 manifest." >&2
    exit 2
fi
if [[ -z "${PROFILED_INTERACTION_MANIFEST:-}" ]]; then
    echo "PROFILED_INTERACTION_MANIFEST is required; production manifest paths have no implicit default." >&2
    exit 2
fi
if [[ -z "${PROFILED_VIDEO_E0_KV_PER_M:-}" ]]; then
    echo "PROFILED_VIDEO_E0_KV_PER_M is required; E0 has no production default." >&2
    exit 2
fi
WARPX_EXE="${RREA_WARPX_EXE}"
ACTUAL_SBATCH_SHA256=$(sha256sum "$(readlink -f "${BASH_SOURCE[0]}")" | cut -d' ' -f1)
export RREA_CD_CANONICAL_SBATCH_SHA256="${ACTUAL_SBATCH_SHA256}"
if [[ -n "${RREA_CD_EXPECTED_SBATCH_SHA256:-}" ]]; then
    if [[ -z "${RREA_WARPX_EXE_SHA256:-}" ]]; then
        echo "RREA_WARPX_EXE_SHA256 is required by an authenticated C&D campaign." >&2
        exit 2
    fi
    if [[ "${ACTUAL_SBATCH_SHA256}" != "${RREA_CD_EXPECTED_SBATCH_SHA256}" ]]; then
        echo "canonical sbatch SHA-256 differs from the authenticated campaign plan." >&2
        exit 2
    fi
    ACTUAL_WARPX_EXE_SHA256=$(sha256sum "${WARPX_EXE}" | cut -d' ' -f1)
    if [[ "${ACTUAL_WARPX_EXE_SHA256}" != "${RREA_WARPX_EXE_SHA256}" ]]; then
        echo "WarpX executable SHA-256 differs from the authenticated campaign plan." >&2
        exit 2
    fi
fi
PYTHON_BIN="${PYTHON_BIN:-/cluster/projects/nn9526k/dsarria/miniconda3/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

PERMANENT_OUT="${REMOTE_ROOT}/runs/profiled_video_schema6_${SLURM_JOB_ID:-manual}"
SCRATCH_BASE="${LOCALSCRATCH:-${SCRATCH:-/localscratch/${SLURM_JOB_ID:-manual}}}"
OUT="${PROFILED_VIDEO_SCRATCH_OUT:-${SCRATCH_BASE}/profiled_video_schema6_${SLURM_JOB_ID:-manual}}"
CAPTURE_OUT="${OUT}/capture"
mkdir -p "${CAPTURE_OUT}" "${PERMANENT_OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"
if [[ -n "${RREA_CD_EXPECTED_SBATCH_SHA256:-}" ]]; then
    if [[ -z "${RREA_CD_EXPECTED_RUNTIME_SOURCE_SET_SHA256:-}" ]]; then
        echo "authenticated C&D campaign lacks the expected runtime source-set SHA-256." >&2
        exit 2
    fi
    ACTUAL_RUNTIME_SOURCE_SET_SHA256=$(
        "${PYTHON_BIN}" - "${REPO_ROOT}" <<'PY'
from pathlib import Path
import sys

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root / "scripts"))
from rrea_cd_contract import cd_campaign_runtime_source_set

print(cd_campaign_runtime_source_set(root)["source_set_sha256"])
PY
    )
    if [[ "${ACTUAL_RUNTIME_SOURCE_SET_SHA256}" != "${RREA_CD_EXPECTED_RUNTIME_SOURCE_SET_SHA256}" ]]; then
        echo "campaign runtime source set differs from the authenticated certificate/plan." >&2
        exit 2
    fi
    export RREA_CD_RUNTIME_SOURCE_SET_SHA256="${ACTUAL_RUNTIME_SOURCE_SET_SHA256}"
fi

# Single-source values the sbatch logic itself needs (drain-leg guard,
# macro count).  Same validated loader as the driver -- a malformed or
# typo'd config/rrea_defaults.json aborts the leg here, loudly.
eval "$("${PYTHON_BIN}" - <<'PY'
import sys
sys.path.insert(0, "scripts")
from rrea_run_support import CAPTURE_DEFAULTS, DEFAULT_SEED_MACRO_COUNT
print(f"JSON_STOP_TIME_S={CAPTURE_DEFAULTS['stop_time_s']}")
print(f"JSON_DT_S={CAPTURE_DEFAULTS['dt_s']}")
print(f"JSON_SEED_MACRO_COUNT={DEFAULT_SEED_MACRO_COUNT}")
PY
)"

# Stop the background checkpoint rotator and BLOCK until it has actually
# exited (review fix 2026-07-21): a bare kill returns immediately, so a
# rotation `rm -rf` in flight could otherwise race the final prune/staging
# that runs right after. `wait` is the barrier.
stop_rotator() {
    if [[ -n "${ROTATE_PID:-}" ]]; then
        kill "${ROTATE_PID}" 2>/dev/null || true
        wait "${ROTATE_PID}" 2>/dev/null || true
        ROTATE_PID=""
    fi
}

# Verify a run_finalized.json marker actually points at a present archive
# before treating a leg as a completed no-op (review fix 2026-07-21): the
# marker existing is not proof the archive it names still exists. Existence +
# non-empty is always checked; a full SHA re-hash of the (tens-of-GB) archive
# is opt-in via PROFILED_VIDEO_VERIFY_ARCHIVE_HASH=1 to avoid re-hashing on
# every queued drain leg. Returns 0 (ok) / non-zero (missing/mismatch/bad JSON).
verify_finalized_archive() {
    "${PYTHON_BIN}" - "$1" "${PROFILED_VIDEO_VERIFY_ARCHIVE_HASH:-0}" <<'PY'
import glob, hashlib, json, os, sys
try:
    d = json.load(open(sys.argv[1]))
    arch, want = d["archive"], d["archive_sha256"]
except Exception:
    sys.exit(1)
attempts = sorted(
    glob.glob(os.path.join(os.path.dirname(sys.argv[1]), "command_attempts", "attempt_*.json")),
    key=lambda path: int(os.path.splitext(os.path.basename(path))[0].split("_")[-1]),
)
if not attempts or d.get("format") != "rrea_run_finalized_v2":
    sys.exit(1)
latest = attempts[-1]
with open(latest, "rb") as f:
    latest_sha = hashlib.sha256(f.read()).hexdigest()
if os.path.basename(latest) != d.get("attempt_record") or latest_sha != d.get("attempt_record_sha256"):
    sys.exit(1)
if not (isinstance(arch, str) and os.path.isfile(arch) and os.path.getsize(arch) > 0):
    sys.exit(1)
if sys.argv[2] == "1":
    h = hashlib.sha256()
    with open(arch, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    sys.exit(0 if h.hexdigest() == want else 1)
sys.exit(0)
PY
}

stage_outputs() {
    local status=$?
    # Best-effort staging: this EXIT trap must NEVER die early (review fix
    # 2026-07-18: under errexit+pipefail an empty checkpoint search aborted
    # the trap before the status files were written), so drop errexit for
    # the whole handler.  The job still exits with the original status.
    set +e
    stop_rotator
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
        # ALWAYS preserve the final COMPLETE checkpoint (highest step whose
        # rrea_checkpoint/COMPLETE marker exists) so the run can be extended
        # past stop_time via amr.restart without redoing from step 0.  A
        # wall-time kill can leave the very newest chk dir mid-write, so the
        # marker filter is required (review fix 2026-07-18).  Post-run
        # cleanup may delete intermediate chk* dirs but NEVER this one.
        local last_chk=""
        last_chk=$(find "${OUT}" -maxdepth 1 -type d -name 'chk*' 2>/dev/null \
            | grep -E '/chk[0-9]+$' | sort -V \
            | while read -r c; do [[ -f "${c}/rrea_checkpoint/COMPLETE" ]] && echo "${c}"; done \
            | tail -1) || true
        if [[ -n "${last_chk}" && -d "${last_chk}" ]]; then
            # Record the staged-checkpoint marker ONLY on rsync success --
            # a marker without the data would falsely claim a restart anchor.
            if rsync -a "${last_chk}" "${PERMANENT_OUT}/"; then
                printf '%s\n' "$(basename "${last_chk}")" > "${PERMANENT_OUT}/final_checkpoint_name.txt"
            else
                echo "WARNING: rsync of final checkpoint ${last_chk} FAILED; no restart anchor staged" >&2
            fi
        else
            echo "WARNING: no COMPLETE checkpoint found in ${OUT}; nothing staged as restart anchor" >&2
        fi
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
echo "restart_from=${PROFILED_VIDEO_RESTART_FROM:-<fresh run>}"
echo "=== dusage (space + files) at leg start ==="
env -u PYTHONPATH -u PYTHONHOME dusage 2>/dev/null | grep nn9526k || true

# Restart legs (PROFILED_VIDEO_RESTART_FROM = 'auto' or a chkNNNNNN path)
# resume the SAME scratch run dir; the driver trims the capture to the
# checkpoint step and the engine appends. Physics flags must be identical to
# the original leg (checkpoint-v2 strict match); the executable and the MPI
# rank count are also strict-matched UNLESS the leg carries the explicit
# restart-epoch escalation below (restart_epoch_2026_08).
if [[ -n "${PROFILED_VIDEO_RESTART_FROM:-}" ]]; then
    if [[ -z "${PROFILED_VIDEO_SCRATCH_OUT:-}" ]]; then
        echo "PROFILED_VIDEO_RESTART_FROM requires PROFILED_VIDEO_SCRATCH_OUT (the existing run dir)" >&2
        exit 2
    fi
    # Chained-leg no-op guard: if the run already reached stop_time, exit 0
    # so queued dependency legs drain harmlessly after completion.
    RESTART_STOP_S="${PROFILED_VIDEO_STOP_TIME_S:-${JSON_STOP_TIME_S}}"
    RESTART_DT_S="${PROFILED_VIDEO_DT_S:-${JSON_DT_S}}"
    if [[ -s "${CAPTURE_OUT}/rrea_reduced.csv" ]]; then
        LAST_T=$(tail -1 "${CAPTURE_OUT}/rrea_reduced.csv" | cut -d, -f2)
        if awk -v t="${LAST_T}" -v s="${RESTART_STOP_S}" -v d="${RESTART_DT_S}" \
            'BEGIN{exit !(t+0 >= s-d)}'; then
            # A dirty final row is NOT completion (round-3/4 review fixes
            # 2026-07-19): the driver summary proves only a clean ENGINE
            # exit, and run_finalized.json is written at the very end of
            # the sbatch after the stream checks + archive + checksum all
            # succeeded. Require BOTH before declaring no-op; otherwise
            # fall through and restart from the last COMPLETE checkpoint
            # -- a near-complete leg re-runs ~0 steps and re-executes the
            # whole finalization tail.
            _finalized_ok=0
            if [[ -s "${CAPTURE_OUT}/run_finalized.json" ]] \
               && verify_finalized_archive "${CAPTURE_OUT}/run_finalized.json"; then
                _finalized_ok=1
            fi
            if [[ -s "${CAPTURE_OUT}/profiled_video_capture_summary.json" \
                  && "${_finalized_ok}" == "1" ]]; then
                echo "run already complete (t=${LAST_T} s >= stop_time ${RESTART_STOP_S} s, summary + verified finalization archive present); this leg is a no-op"
                exit 0
            fi
            if [[ ! -s "${CAPTURE_OUT}/profiled_video_capture_summary.json" ]]; then
                echo "final diagnostic row present (t=${LAST_T} s) but the capture summary is missing -- previous leg died during finalization; restarting"
            elif [[ ! -s "${CAPTURE_OUT}/run_finalized.json" ]]; then
                echo "run reached stop_time (t=${LAST_T} s) but run_finalized.json is missing -- previous leg died during archive/staging; restarting to retry finalization"
            else
                echo "run reached stop_time (t=${LAST_T} s) and run_finalized.json exists but its archive is missing or (with PROFILED_VIDEO_VERIFY_ARCHIVE_HASH=1) its SHA mismatches -- re-running finalization" >&2
            fi
        fi
        echo "resuming run at t=${LAST_T} s toward stop_time ${RESTART_STOP_S} s"
    fi
fi

# Checkpoint rotation (user rule 2026-07-17: keep only the last checkpoint).
# While WarpX runs, keep the newest TWO *COMPLETE* chk dirs and delete older
# COMPLETE ones plus AMReX chk*.old.* renames. Incomplete/mid-write dirs are
# never touched and never counted here, so the newest COMPLETE restart anchor
# can never be pruned away by a pair of newer incomplete dirs (review fix
# 2026-07-21: the rotator previously kept the newest two *numeric* dirs, which
# could delete the only COMPLETE checkpoint). After a successful leg the
# scratch is pruned to the single newest COMPLETE checkpoint.
rotate_checkpoints() {
    while true; do
        sleep 600
        mapfile -t _chks < <(find "${OUT}" -maxdepth 1 -type d -name 'chk*' 2>/dev/null \
            | grep -E '/chk[0-9]+$' | sort -V \
            | while read -r c; do [[ -f "${c}/rrea_checkpoint/COMPLETE" ]] && echo "${c}"; done)
        local n=${#_chks[@]}
        if (( n > 2 )); then
            local old
            for old in "${_chks[@]:0:n-2}"; do
                { rm -rf "${old}" && echo "checkpoint rotation: removed COMPLETE ${old}"; } \
                    || echo "WARNING: checkpoint rotation failed to remove ${old}" >&2
            done
        fi
        find "${OUT}" -maxdepth 1 -type d -name 'chk*.old.*' -exec rm -rf {} + 2>/dev/null || true
    done
}

MANIFEST="${PROFILED_INTERACTION_MANIFEST}"

if [[ -n "${PROFILED_VIDEO_CLOUD_CURRENT_CLOSURE:-}" ]]; then
    echo "PROFILED_VIDEO_CLOUD_CURRENT_CLOSURE was removed 2026-07; unset it (PIC/fluid carrier drift is the only supported path)." >&2
    exit 2
fi

test -x "${WARPX_EXE}"
test -s EFIELD_profile/digitized_efield_profile.csv
test -s EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv
test -s "${MANIFEST}"

"${PYTHON_BIN}" -m py_compile \
    scripts/rrea_file_integrity.py \
    scripts/rrea_cd_contract.py \
    scripts/rrea_profiled_atmosphere.py \
    scripts/rrea_run_support.py \
    scripts/run_rrea_profiled_video_capture.py

CAPTURE_ARGS=(
    scripts/run_rrea_profiled_video_capture.py
    --warpx-exe "${WARPX_EXE}"
    --output-dir "${CAPTURE_OUT}"
    --run-root "${OUT}"
    --manifest "${MANIFEST}"
    --manifest-sha256 "${PROFILED_INTERACTION_MANIFEST_SHA256}"
    --launcher srun
    --ranks "${SLURM_NTASKS:-32}"
    --cpus-per-rank "${SLURM_CPUS_PER_TASK:-1}"
    # Keep AMReX/MLMG globally serial even when extra CPUs are allocated for
    # the scoped transport/fluid regions.
    --omp-threads "${PROFILED_VIDEO_OMP_THREADS:-1}"
    # custom mode: explicit represented electron population. Screening and
    # carrier dynamics are self-consistent.
    --e0-peak-kv-per-m "${PROFILED_VIDEO_E0_KV_PER_M}"
    --native-ion-drift
)
# Every numeric capture default lives in config/rrea_defaults.json
# (capture_defaults) and is resolved by the driver.  The sbatch passes a
# flag ONLY when a per-run env override is explicitly set -- it carries
# NO numeric defaults of its own.
append_if_set() {
    if [[ -n "${2:-}" ]]; then
        CAPTURE_ARGS+=("$1" "$2")
    fi
}
append_if_set --n-cell-r "${PROFILED_VIDEO_N_CELL_R:-}"
append_if_set --n-cell-z "${PROFILED_VIDEO_N_CELL_Z:-}"
append_if_set --domain-radius-m "${PROFILED_VIDEO_DOMAIN_RADIUS_M:-}"
append_if_set --video-nr "${PROFILED_VIDEO_NR:-}"
append_if_set --video-nz "${PROFILED_VIDEO_NZ:-}"
# No video-extent or energy-threshold flags: the capture grid always
# spans the full domain (full-info mandate) and the threshold is the
# frozen video-contract constant; crop at render time only.
append_if_set --dt-s "${PROFILED_VIDEO_DT_S:-}"
append_if_set --stop-time-s "${PROFILED_VIDEO_STOP_TIME_S:-}"
append_if_set --early-stop-s "${PROFILED_VIDEO_EARLY_STOP_S:-}"
append_if_set --diag-interval "${PROFILED_VIDEO_DIAG_INTERVAL:-}"
append_if_set --seed-time-window-s "${PROFILED_VIDEO_SEED_TIME_WINDOW_S:-}"
append_if_set --channel-radius-m "${PROFILED_VIDEO_CHANNEL_RADIUS_M:-}"
append_if_set --ion-mobility-model "${PROFILED_ION_MOBILITY_MODEL:-}"
append_if_set --positive-ion-reduced-mobility-stp-m2-per-vs "${PROFILED_POS_ION_K0:-}"
append_if_set --negative-ion-reduced-mobility-stp-m2-per-vs "${PROFILED_NEG_ION_K0:-}"
append_if_set --ion-mobility-density-ratio-floor "${PROFILED_ION_DENSITY_RATIO_FLOOR:-}"
append_if_set --ion-drift-cfl "${PROFILED_ION_DRIFT_CFL:-}"
append_if_set --electron-reduced-mobility-stp-m2-per-vs "${PROFILED_ELECTRON_K0:-}"
append_if_set --attachment-nu3-stp-s "${PROFILED_ATTACHMENT_NU3:-}"
# Unset means the deck owns the transport cutoff.  Set it only to run a
# cutoff A/B on one executable and one bundle: the tables are general across
# cutoffs, so the flag is the sole difference between the two legs.
append_if_set --low-energy-cutoff-eV "${PROFILED_VIDEO_LOW_ENERGY_CUTOFF_EV:-}"
append_if_set --early-frames "${PROFILED_VIDEO_EARLY_FRAMES:-}"
append_if_set --late-frames "${PROFILED_VIDEO_LATE_FRAMES:-}"
if [[ -n "${PROFILED_VIDEO_CAPTURE_FINAL_TIME_S:-}" ]]; then
    CAPTURE_ARGS+=(
        --video-capture-final-time-s "${PROFILED_VIDEO_CAPTURE_FINAL_TIME_S}"
    )
fi

if [[ -z "${PROFILED_VIDEO_RESTART_FROM:-}" ]]; then
    CAPTURE_ARGS+=(--overwrite-output)
fi

SEED_SOURCE_MODEL="${PROFILED_VIDEO_SEED_SOURCE_MODEL:-production_mono_1mev}"
CAPTURE_ARGS+=(--seed-source-model "${SEED_SOURCE_MODEL}")
CAPTURE_ARGS+=(--seed-realization-id "${PROFILED_VIDEO_SEED_REALIZATION_ID:-0}")
if [[ -n "${PROFILED_VIDEO_TRANSPORT_RNG_SEED:-}" ]]; then
    CAPTURE_ARGS+=(--transport-rng-seed "${PROFILED_VIDEO_TRANSPORT_RNG_SEED}")
fi
if [[ "${SEED_SOURCE_MODEL}" == "coleman_dwyer_7p2mev" ]]; then
    # The default is 100k unit-weight simultaneous seeds. The only permitted
    # escalation is an explicitly labeled 200k run after inadequate 100k
    # ensemble statistics; the driver still disables population resampling.
    CAPTURE_ARGS+=(--cd-plane-diagnostics)
    if [[ "${PROFILED_VIDEO_CD_SEED_ESCALATION_200K:-0}" == "1" ]]; then
        if [[ -z "${PROFILED_VIDEO_CD_SEED_ESCALATION_REASON:-}" ]]; then
            echo "PROFILED_VIDEO_CD_SEED_ESCALATION_REASON is required for the 200k C&D escalation." >&2
            exit 2
        fi
        CAPTURE_ARGS+=(
            --cd-seed-escalation-200k
            --cd-seed-escalation-reason "${PROFILED_VIDEO_CD_SEED_ESCALATION_REASON}"
        )
    fi
else
    # Production source: the macro default comes from the single JSON source
    # (validated bridge above); represented physical weight likewise unless
    # a per-run override is set.
    CAPTURE_ARGS+=(--macro-count "${PROFILED_VIDEO_MACRO_COUNT:-${JSON_SEED_MACRO_COUNT}}")
    append_if_set --injected-real-electrons \
        "${PROFILED_VIDEO_INJECTED_REAL_ELECTRONS:-}"
fi
if [[ -n "${PROFILED_VIDEO_MAX_ELECTRON_MACROS:-}" \
   || -n "${PROFILED_VIDEO_MAX_PHOTON_MACROS:-}" \
   || -n "${PROFILED_VIDEO_MAX_POSITRON_MACROS:-}" ]]; then
    : "${PROFILED_VIDEO_MAX_ELECTRON_MACROS:?set all three strict macro ceilings}"
    : "${PROFILED_VIDEO_MAX_PHOTON_MACROS:?set all three strict macro ceilings}"
    : "${PROFILED_VIDEO_MAX_POSITRON_MACROS:?set all three strict macro ceilings}"
    CAPTURE_ARGS+=(--max-electron-macros "${PROFILED_VIDEO_MAX_ELECTRON_MACROS}")
    CAPTURE_ARGS+=(--max-photon-macros "${PROFILED_VIDEO_MAX_PHOTON_MACROS}")
    CAPTURE_ARGS+=(--max-positron-macros "${PROFILED_VIDEO_MAX_POSITRON_MACROS}")
fi

# Ambient-field radial taper (default OFF; enable per run by setting BOTH
# TAPER_R_START_M and TAPER_R_END_M). The fade must be wide: the driver
# aborts if the estimated fringe |Er| = 1.875*(column potential/2)/width
# exceeds 0.5*E0 (production 10 km config: 2000 -> 10000 m, ~37 kV/m).
if [[ -n "${TAPER_R_START_M:-}" ]]; then
    CAPTURE_ARGS+=(--field-taper-r-start-m "${TAPER_R_START_M}")
fi
if [[ -n "${TAPER_R_END_M:-}" ]]; then
    CAPTURE_ARGS+=(--field-taper-r-end-m "${TAPER_R_END_M}")
fi

# Warp-aware capture: extra frames paced by the cinematic playback schedule
# (same spec format as the renderer's --warp-spec) so the time-warped render
# interpolates only across tiny gaps.
if [[ -n "${PROFILED_VIDEO_WARP_CAPTURE_SPEC:-}" ]]; then
    CAPTURE_ARGS+=(--warp-capture-spec "${PROFILED_VIDEO_WARP_CAPTURE_SPEC}")
    append_if_set --warp-capture-fps "${PROFILED_VIDEO_WARP_CAPTURE_FPS:-}"
fi
# Rank-aware max_grid_size defaulting (64, or 32 at >=64 ranks) now lives
# in the driver next to the other json defaults; pass only an override.
append_if_set --max-grid-size "${PROFILED_VIDEO_MAX_GRID_SIZE:-}"
if [[ -n "${PROFILED_VIDEO_TRANSPORT_OMP_THREADS:-}" ]]; then
    CAPTURE_ARGS+=(--transport-omp-threads "${PROFILED_VIDEO_TRANSPORT_OMP_THREADS}")
fi
if [[ -n "${PROFILED_VIDEO_FLUID_OMP_THREADS:-}" ]]; then
    CAPTURE_ARGS+=(--fluid-omp-threads "${PROFILED_VIDEO_FLUID_OMP_THREADS}")
fi
# (The old 'default' sentinel that omitted the flag is retired: the json
# default is always resolved by the driver now.)
append_if_set --poisson-max-bottom-iterations \
    "${PROFILED_VIDEO_POISSON_MAX_BOTTOM_ITERATIONS:-}"
# Particle load balancing (the avalanche concentrates in the seed channel).
if [[ -n "${PROFILED_VIDEO_LOAD_BALANCE_INTERVALS:-}" ]]; then
    CAPTURE_ARGS+=(--load-balance-intervals "${PROFILED_VIDEO_LOAD_BALANCE_INTERVALS}")
fi
# WarpX checkpoints for multi-day safety (restart leg: amr.restart <chk dir>;
# checkpoint-v2 restore aborts unless executable, physics configuration,
# manifest SHA, mesh, and MPI rank count match -- executable and rank count
# relaxable ONLY via the restart-epoch escalation; checkpoint v1 is
# unsupported).
if [[ -n "${PROFILED_VIDEO_CHECKPOINT_INT:-}" ]]; then
    CAPTURE_ARGS+=(--checkpoint-interval "${PROFILED_VIDEO_CHECKPOINT_INT}")
    CAPTURE_ARGS+=(--checkpoint-prefix "${OUT}/chk")
fi
if [[ -n "${PROFILED_VIDEO_EXTRA_WARPX_ARGS:-}" ]]; then
    for extra in ${PROFILED_VIDEO_EXTRA_WARPX_ARGS}; do
        CAPTURE_ARGS+=(--extra-warpx-arg "${extra}")
    done
fi
if [[ -n "${PROFILED_VIDEO_RESTART_FROM:-}" ]]; then
    CAPTURE_ARGS+=(--restart-checkpoint "${PROFILED_VIDEO_RESTART_FROM}")
fi
# restart_epoch_2026_08: continuation-epoch escalation.  Setting the REASON
# arms a BREAK leg (engine rebuild and/or MPI rank-count change: engine and
# driver tolerate and RECORD the metadata deviations instead of aborting).
# ACK=1 alone is the standing driver-side acknowledgment every later leg of
# an epoch-broken run needs: leg-1 command.json (ranks / executable sha /
# canonical sbatch sha) is write-once, so those provenance comparisons stay
# mismatched forever after a break.  Cannot ride EXTRA_WARPX_ARGS -- rrea.*
# is a protected prefix there.
if [[ -n "${PROFILED_VIDEO_RESTART_EPOCH_REASON:-}" ]]; then
    CAPTURE_ARGS+=(
        --restart-epoch-break
        --restart-epoch-reason "${PROFILED_VIDEO_RESTART_EPOCH_REASON}"
    )
fi
if [[ "${PROFILED_VIDEO_RESTART_EPOCH_ACK:-0}" == "1" ]]; then
    CAPTURE_ARGS+=(--restart-epoch-acknowledged)
fi
# adaptive_resample_v1 population control.  The target comes from the
# SINGLE source config/rrea_defaults.json; do not override it here except
# with PROFILED_VIDEO_POPULATION_TARGET=0 to disable control entirely
# (the strict C&D campaign).  Strict-matched across restart legs.
if [[ -n "${PROFILED_VIDEO_POPULATION_TARGET:-}" ]]; then
    CAPTURE_ARGS+=(--population-target-electron-macros "${PROFILED_VIDEO_POPULATION_TARGET}")
fi
if [[ -n "${PROFILED_VIDEO_POPULATION_INTERVAL:-}" ]]; then
    CAPTURE_ARGS+=(--population-control-interval "${PROFILED_VIDEO_POPULATION_INTERVAL}")
fi
if [[ -n "${PROFILED_VIDEO_POPULATION_SPLIT_MIN_WEIGHT:-}" ]]; then
    CAPTURE_ARGS+=(--population-split-min-weight "${PROFILED_VIDEO_POPULATION_SPLIT_MIN_WEIGHT}")
fi
# A Coleman-Dwyer realization refuses resampling unless it is opted into with a
# reason, because the certified campaign pools realizations and resampling adds
# variance. Both variables are required together; the driver rejects either
# alone, so a half-set job fails at argument parsing rather than mid-run.
if [[ -n "${PROFILED_VIDEO_CD_ALLOW_RESAMPLING:-}" ]]; then
    CAPTURE_ARGS+=(--cd-allow-population-resampling)
fi
if [[ -n "${PROFILED_VIDEO_CD_RESAMPLING_REASON:-}" ]]; then
    CAPTURE_ARGS+=(
        --cd-population-resampling-reason "${PROFILED_VIDEO_CD_RESAMPLING_REASON}")
fi
# Reduced-statistics engine diagnostic (timestep ladders). Never a campaign
# realization; the C&D campaign contract rejects it outright.
if [[ -n "${PROFILED_VIDEO_CD_DIAGNOSTIC_SEEDS:-}" ]]; then
    CAPTURE_ARGS+=(--cd-diagnostic-seed-count "${PROFILED_VIDEO_CD_DIAGNOSTIC_SEEDS}")
fi
if [[ -n "${PROFILED_VIDEO_CD_DIAGNOSTIC_REASON:-}" ]]; then
    CAPTURE_ARGS+=(--cd-diagnostic-reason "${PROFILED_VIDEO_CD_DIAGNOSTIC_REASON}")
fi

rotate_checkpoints &
ROTATE_PID=$!

"${PYTHON_BIN}" "${CAPTURE_ARGS[@]}"

stop_rotator
# Leg finished cleanly: prune scratch to the single newest COMPLETE
# checkpoint (keep-only-last rule; the marker filter also drops any
# incomplete newer dir so an incomplete chk can never be the survivor).
mapfile -t FINAL_CHKS < <(find "${OUT}" -maxdepth 1 -type d -name 'chk*' 2>/dev/null | grep -E '/chk[0-9]+$' | sort -V)
KEEP_CHK=""
for c in "${FINAL_CHKS[@]}"; do
    [[ -f "${c}/rrea_checkpoint/COMPLETE" ]] && KEEP_CHK="${c}"
done
for old in "${FINAL_CHKS[@]}"; do
    if [[ "${old}" != "${KEEP_CHK}" ]]; then
        { rm -rf "${old}" && echo "post-leg prune: removed ${old}"; } \
            || echo "WARNING: post-leg prune failed to remove ${old}" >&2
    fi
done
find "${OUT}" -maxdepth 1 -type d -name 'chk*.old.*' -exec rm -rf {} + 2>/dev/null || true

test -s "${CAPTURE_OUT}/rrea_video/video_frames.bin"
test -s "${CAPTURE_OUT}/rrea_video/video_frame_metadata.csv"
test -s "${CAPTURE_OUT}/profiled_video_capture_summary.json"

# Rendering/encoding is local, or on-cluster via the dedicated
# cluster/olivia/slurm_rrea_profiled_video_render.sbatch job.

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

# Whole-job finalization marker (round-4 review fix 2026-07-19): written
# ONLY after the stream checks and the archive + checksum all succeeded
# (set -e guarantees ordering). The chained-leg no-op guard requires this
# marker, so a leg that dies during finalization is retried rather than
# mistaken for complete (the driver summary alone only proves the ENGINE
# exited cleanly).
ARCHIVE_SHA=$(cut -d' ' -f1 "${ARCHIVE}.sha256")
shopt -s nullglob
COMMAND_ATTEMPTS=("${CAPTURE_OUT}"/command_attempts/attempt_*.json)
if (( ${#COMMAND_ATTEMPTS[@]} == 0 )); then
    echo "cannot finalize: no immutable command-attempt record" >&2
    exit 1
fi
LATEST_ATTEMPT=$(printf '%s\n' "${COMMAND_ATTEMPTS[@]}" | sort -V | tail -n 1)
LATEST_ATTEMPT_SHA=$(sha256sum "${LATEST_ATTEMPT}" | cut -d' ' -f1)
printf '{"format": "rrea_run_finalized_v2", "job_id": "%s", "finalized_utc": "%s", "archive": "%s", "archive_sha256": "%s", "attempt_record": "%s", "attempt_record_sha256": "%s"}\n' \
    "${SLURM_JOB_ID:-manual}" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    "${ARCHIVE}" "${ARCHIVE_SHA}" "$(basename "${LATEST_ATTEMPT}")" \
    "${LATEST_ATTEMPT_SHA}" > "${CAPTURE_OUT}/run_finalized.json"
echo "finalization marker written: ${CAPTURE_OUT}/run_finalized.json"

ln -sfn "${PERMANENT_OUT}" "${REMOTE_ROOT}/runs/profiled_video_schema6_latest"
du -sh "${PERMANENT_OUT}" || true
find "${PERMANENT_OUT}" -type f | wc -l || true
date
echo "profiled schema-6/video-v3 scratch output: ${OUT}"
echo "profiled schema-6/video-v3 staged output: ${PERMANENT_OUT}"
echo "re-render archive: ${ARCHIVE}"
