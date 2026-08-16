#!/usr/bin/env bash
# Phase 4 of the fluid-closure re-anchor, unattended end to end.
#
# Chains committed tooling only: wait for the baseline to reach the |M| peak,
# stop it, check the Phase 3 electron/ion split prediction, run the four scan
# points, compare. Nothing here is a physics step of its own.
#
# Paths come from the environment so this is not machine-specific:
#   RREA_RUN_ROOT   run directory root            (default $HOME/rrea_runs)
#   RREA_WARPX_EXE  WarpX executable
#   TARGET_US       baseline stop point in us     (default 76)
# The repo is located from this script, not assumed to be the cwd.
set -u

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
ROOT=${RREA_RUN_ROOT:-$HOME/rrea_runs}
EXE=${RREA_WARPX_EXE:-$HOME/rrea_build/opt/warpx-26.06-rz-mpi/bin/warpx.rz.MPI.OMP.DP.PDP.EB}
MAN="$REPO/rrea_transport_tables/schema6/production/manifest.json"
SHA=c3296cf0cc9d01eaefbd1fe73e4591dbac8ab079c0d10c27cb7b5c2247ebef35
LOG="$ROOT/phase4_sequence.log"
TARGET_US=${TARGET_US:-76}
RANKS=${RREA_RANKS:-12}

exec >> "$LOG" 2>&1
echo "=== sequence start $(date --iso-8601=seconds), baseline target ${TARGET_US} us ==="

cd "$REPO" || exit 1
python3 scripts/watch_rrea_population_plateau.py "$ROOT/phase4_baseline" --until-us "$TARGET_US"
WATCH_RC=$?
# The watcher's exit code is the ONLY thing separating "reached the target"
# from "the baseline died" or "the watcher crashed". Killing the capture and
# launching four scan points on a crashed watcher was the worst failure mode
# this script had.
if [ "$WATCH_RC" -ne 0 ]; then
    echo "=== BASELINE WAIT FAILED (watcher exit $WATCH_RC) $(date --iso-8601=seconds); NOT stopping anything, NOT scanning ==="
    exit "$WATCH_RC"
fi
echo "=== baseline reached ${TARGET_US} us $(date --iso-8601=seconds); stopping it ==="
# Kill by scoped pattern: only the baseline's driver (its cmdline carries the
# output dir), never a scan point or an unrelated capture on this machine.
pkill -f "run_rrea_profiled_video_capture.*phase4_baseline"; sleep 5
pkill -f "warpx.rz.*phase4_baseline"; sleep 10

echo "=== split at the |M| peak (the Phase 3 prediction check) ==="
python3 scripts/compare_rrea_fluid_closure_scan.py split "$ROOT/phase4_baseline" | tail -25

echo "=== scan points $(date --iso-8601=seconds) ==="
python3 scripts/run_rrea_fluid_closure_scan.py \
    --warpx-exe "$EXE" --run-root "$ROOT" \
    --manifest "$MAN" --manifest-sha256 "$SHA" --ranks "$RANKS"
SCAN_RC=$?
[ "$SCAN_RC" -ne 0 ] && echo "=== SCAN INCOMPLETE (exit $SCAN_RC) -- comparison below is partial ==="

echo "=== scan comparison $(date --iso-8601=seconds) ==="
shopt -s nullglob
POINTS=("$ROOT"/scan_*)
if [ "${#POINTS[@]}" -eq 0 ]; then
    echo "no scan_* directories exist -- nothing to compare"
    exit 1
fi
python3 scripts/compare_rrea_fluid_closure_scan.py scan \
    "$ROOT/phase4_baseline" "${POINTS[@]}" | tail -40
echo "=== PHASE4_SEQUENCE_DONE rc=$SCAN_RC $(date --iso-8601=seconds) ==="
exit "$SCAN_RC"
