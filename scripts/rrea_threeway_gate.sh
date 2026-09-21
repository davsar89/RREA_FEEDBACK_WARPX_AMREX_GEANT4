#!/bin/bash
# The normalized three-backend comparison. Every previous CPU/GPU comparison
# here left WarpX's backend-dependent defaults implicit, so it confounded
# "CUDA versus CPU" with "sorting versus none" and "tiled versus untiled".
# Align both explicitly on all three arms, hold the box layout, seed, thread
# count and module switches fixed, and run each arm twice so within-arm
# reproducibility is established before any cross-arm difference is read.
#   PRE   pre-GPU CPU   (main's vintage, Release)
#   CPU   post-GPU CPU  (this branch, RelWithDebInfo)
#   GPU   CUDA
# The correctness conclusion does not depend on the runtimes matching, but the
# state record rides along because the GPU arm's speed is session-dependent and
# the cheapest time to capture that is while runs are happening anyway.
set -uo pipefail
TW_ROOT=${TW_ROOT:-/home/david/gpu_ab}
export TW_ROOT
PRE=${RREA_PRE_EXE:-/home/david/rrea_build/warpx/bin/warpx.rz.MPI.OMP.DP.PDP.EB}
CPU=${RREA_CPU_EXE:-/home/david/rrea_cpu_gpuport/build/bin/warpx.rz.MPI.OMP.DP.PDP.EB}
GPU=${RREA_GPU_EXE:-/home/david/rrea_cuda/build/bin/warpx.rz.NOMPI.CUDA.DP.PDP.EB}
for e in "$PRE" "$CPU" "$GPU"; do [ -x "$e" ] || { echo "MISSING $e"; exit 1; }; done
mapfile -t ARGS < ${TW_ROOT}/argv_base.txt
MAN=${TW_ROOT}/tw_manifest.txt

# Identical path names do not establish identical contents, and an mtime is
# weaker than a hash. Pin what actually ran, the mutable argument file included.
{
  echo "date $(date -Is)"
  sha256sum "$PRE" "$CPU" "$GPU" ${TW_ROOT}/argv_base.txt
  echo "argv_base ($(wc -l < ${TW_ROOT}/argv_base.txt) lines):"
  sed 's/^/    /' ${TW_ROOT}/argv_base.txt
} > "$MAN"

# MemAvailable is the pressure-relevant figure, not MemFree, and PSI reports
# actual stall time. Sampled UNDER LOAD: an idle P-state says nothing about
# clocks during the work, and an unavailable counter is not a zero.
telemetry () {
  # `local` on every loop variable: this function is called from inside the
  # arm loop, and an unlocalized `r` here silently renamed every run's output
  # directory to the last value of this list.
  local res
  {
    echo "--- $1 $(date -Is)"
    grep -E 'MemAvailable|MemFree' /proc/meminfo | tr '\n' ' '; echo
    for res in cpu memory io; do
      printf '  psi %s: %s\n' "$res" "$(head -1 "/proc/pressure/$res" 2>/dev/null || echo unavailable)"
    done
    printf '  gpu: %s\n' "$(nvidia-smi --query-gpu=clocks.sm,clocks.max.sm,temperature.gpu,power.draw,utilization.gpu,memory.used --format=csv,noheader 2>/dev/null || echo 'nvidia-smi unavailable, not a zero')"
  } >> "$MAN"
}

run () {   # $1 tag  $2 exe  $3... extra
    local tag=$1 exe=$2; shift 2
    local root=${TW_ROOT}/tw_$tag; rm -rf "$root"; mkdir -p "$root/diags"
    telemetry "before $tag"
    ( sleep 25; telemetry "during $tag" ) & local probe=$!
    local t0 t1
    t0=$(python3 -c 'import time;print(time.perf_counter_ns())')
    OMP_NUM_THREADS=1 timeout 3600 "$exe" "${ARGS[@]}" \
        'amr.n_cell=256 128' max_step=10 stop_time=2.5e-8 my_constants.final_time_s=2.5e-8 \
        rrea.video_diag_enable=0 rrea.diag_interval=1 rrea.rng_seed=1 \
        "rrea.output_dir=$root" \
        "diag0.file_prefix=$root/diags/diag0" "diag1.file_prefix=$root/diags/diag1" \
        amr.max_grid_size=64 \
        warpx.sort_intervals=-1 particles.do_tiling=0 \
        "$@" > "$root/stdout.txt" 2> "$root/stderr.txt"
    local rc=$?
    t1=$(python3 -c 'import time;print(time.perf_counter_ns())')
    kill "$probe" 2>/dev/null; wait "$probe" 2>/dev/null
    [ "$rc" -eq 0 ] || { echo "RUN FAILED $tag rc=$rc" >&2; exit 1; }
    # The treatment must be in the run's own record, not only in the command.
    # AMReX echoes the literal it was given, so an explicit 0 prints as "0"
    # where a defaulted bool prints as "false". Accept either spelling of off.
    for k in 'warpx\.sort_intervals = -1' 'particles\.do_tiling = (0|false)'; do
        grep -qhE "$k" "$root"/diags/*/warpx_job_info \
            || { echo "TREATMENT NOT APPLIED $tag: $k" >&2; exit 1; }
    done
    # The CUDA arm carries the treatments under test, so read those back too: a
    # gate run under default flags would prove nothing about the patched path.
    if [ "$exe" = "$GPU" ]; then
        for setting in "transport_workspace_device_arena:${GATE_WORKSPACE:-0}" \
                       "gpu_maxwell:${GATE_MAXWELL:-1}" \
                       "gpu_fluid:${GATE_FLUID:-1}" \
                       "gpu_kinetic_arena_spill:${GATE_ARENA_SPILL:-1}"; do
            local key=${setting%:*} value=${setting##*:}
            case "$value" in 0|1) ;; *) echo "FATAL bad gate flag $setting" >&2; exit 1;; esac
            grep -qhE "^[[:space:]]*rrea[.]${key}[[:space:]]*=[[:space:]]*${value}([[:space:]]|$)" \
                "$root"/diags/*/warpx_job_info \
                || { echo "TREATMENT NOT RECORDED $tag: $setting" >&2; exit 1; }
        done
        # The arena flags are integers, not booleans, so they need their own
        # range check; the audit flag is the one that is still 0|1.
        for setting in "gpu_kinetic_arena_kib:${GATE_ARENA_KIB:-0}"                        "gpu_kinetic_arena_audit:${GATE_ARENA_AUDIT:-0}"; do
            local key=${setting%:*} value=${setting##*:}
            [[ "$value" =~ ^(0|[1-9][0-9]*)$ && ${#value} -le 7 ]]                 || { echo "FATAL bad arena flag $setting" >&2; exit 1; }

            local limit=1048576
            [ "$key" != gpu_kinetic_arena_audit ] || limit=1
            (( value <= limit ))                 || { echo "FATAL arena flag out of range: $setting" >&2; exit 1; }

            local record
            for record in "$root"/diags/*/warpx_job_info; do
                [ -f "$record" ]                     || { echo "FATAL missing job record" >&2; exit 1; }
                grep -qE                     "^[[:space:]]*rrea[.]${key}[[:space:]]*=[[:space:]]*${value}([[:space:]]|$)"                     "$record"                     || { echo "FATAL arena treatment not recorded" >&2; exit 1; }
            done
        done
        # kinetic_backend is a string, so it cannot use the 0|1 validator above.
        case "${GATE_KINETIC:-gpu}" in cpu|gpu) ;; *) echo "FATAL bad GATE_KINETIC" >&2; exit 1;; esac
        grep -qhE "^[[:space:]]*rrea[.]kinetic_backend[[:space:]]*=[[:space:]]*${GATE_KINETIC:-gpu}([[:space:]]|$)" \
            "$root"/diags/*/warpx_job_info \
            || { echo "TREATMENT NOT RECORDED $tag: kinetic_backend" >&2; exit 1; }
    fi
    echo "$(( (t1 - t0) / 1000000 ))" > "$root/ms.txt"
    printf '  ok %-8s %6.2f s\n' "$tag" \
        "$(python3 -c "print(($t1 - $t0) / 1e9)")"
}
for r in 1 2; do
    run "pre_$r" "$PRE"
    run "cpu_$r" "$CPU"
    run "gpu_$r" "$GPU" amrex.the_arena_is_managed=1 amrex.the_arena_init_size=0 \
        "rrea.gpu_maxwell=${GATE_MAXWELL:-1}" "rrea.gpu_fluid=${GATE_FLUID:-1}" \
        "rrea.kinetic_backend=${GATE_KINETIC:-gpu}" \
        rrea.transport_scratch_device_arena=0 \
        "rrea.transport_workspace_device_arena=${GATE_WORKSPACE:-0}" \
        "rrea.gpu_kinetic_arena_kib=${GATE_ARENA_KIB:-0}" \
        "rrea.gpu_kinetic_arena_audit=${GATE_ARENA_AUDIT:-0}" \
        "rrea.gpu_kinetic_arena_spill=${GATE_ARENA_SPILL:-1}"
done

# The trailing echo used to be the last command, so the script returned 0 even
# when the comparator returned 1 -- the mutation test called the comparator
# directly and never saw it. Capture the status, then exit with it.
CHECK="$(dirname "$0")/rrea_threeway_check.py"
[ -s "$CHECK" ] || { echo "FATAL missing or empty comparator: $CHECK" >&2; exit 1; }
python3 "$CHECK"
rc=$?
printf 'gate exit status: %d\n' "$rc"
exit "$rc"
