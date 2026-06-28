#!/usr/bin/env bash
#SBATCH --job-name=gourbin_final
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --array=0-8
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_final_%A_%a.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_final_%A_%a.err

set -euo pipefail

if [[ "${GOURBIN_FINAL_APPROVED:-0}" != "1" ]]; then
    echo "Refusing final array: set GOURBIN_FINAL_APPROVED=1 after two-rate pilot review." >&2
    exit 20
fi

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load CMake/3.31.3-GCCcore-14.2.0 Ninja/1.12.1-GCCcore-14.2.0 git/2.49.0-GCCcore-14.2.0

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
WARPX_EXE="${GOURBIN_WARPX_EXE:-${REMOTE_ROOT}/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz}"
PYTHON_BIN="${PYTHON_BIN:-${REMOTE_ROOT}/containers/warpx-conda/bin/python}"
if [[ ! -x "${PYTHON_BIN}" ]]; then
    PYTHON_BIN="$(command -v python3)"
fi

CASE_IDS=(rate_2.94e13 rate_2.94e14 rate_2.94e15 rate_2.94e16 rate_2.94e17 rate_2.94e18 rate_2.94e19 rate_2.94e20 rate_2.94e21)
case_id="${CASE_IDS[${SLURM_ARRAY_TASK_ID:-0}]}"
ARRAY_ROOT="${GOURBIN_FINAL_ARRAY_ROOT:-${REMOTE_ROOT}/runs/gourbin_self_field_final_${SLURM_ARRAY_JOB_ID:-manual}}"
RUN_DIR="${ARRAY_ROOT}/${case_id}"
TEMPLATE_DIR="${REPO_ROOT}/cases/gourbin_2024/amrex_final_templates"
PRODUCTION_MANIFEST="${REPO_ROOT}/gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json"
PRODUCTION_MANIFEST_SHA="$(sha256sum "${PRODUCTION_MANIFEST}" | awk '{print $1}')"
EXPECTED_PRODUCTION_MANIFEST_SHA="9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d"

mkdir -p "${RUN_DIR}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

echo "Job ${SLURM_ARRAY_JOB_ID:-manual}.${SLURM_ARRAY_TASK_ID:-0} on $(hostname)"
date
echo "case_id=${case_id}"
echo "RUN_DIR=${RUN_DIR}"
echo "PRODUCTION_MANIFEST=${PRODUCTION_MANIFEST}"
echo "PRODUCTION_MANIFEST_SHA=${PRODUCTION_MANIFEST_SHA}"
if [[ "${PRODUCTION_MANIFEST_SHA}" != "${EXPECTED_PRODUCTION_MANIFEST_SHA}" ]]; then
    echo "Unexpected v2 manifest SHA: ${PRODUCTION_MANIFEST_SHA}" >&2
    exit 4
fi
echo "Reminder: read OLIVIA docs, copy git archive HEAD, run cost, and submit this only after pilot approval."

test -x "${WARPX_EXE}"
test -s docs/GOURBIN_TWO_RATE_PILOT_RESULT.md
grep -qx "Two-rate pilot status: passed." docs/GOURBIN_TWO_RATE_PILOT_RESULT.md

"${PYTHON_BIN}" gourbin_rrea_mc_pic_v2_table_set/scripts/validate_rrea_mc_pic_v2_tables.py \
    gourbin_rrea_mc_pic_v2_table_set
"${PYTHON_BIN}" scripts/generate_gourbin_amrex_final_templates.py \
    --output-dir "${TEMPLATE_DIR}" \
    --interaction-table-manifest "${PRODUCTION_MANIFEST}"

input="${TEMPLATE_DIR}/${case_id}/inputs"
schedule="${REPO_ROOT}/cases/gourbin_2024/seed_schedules/${case_id}_seed_schedule.csv"
test -s "${input}"
test -s "${schedule}"
cp "${input}" "${RUN_DIR}/inputs.used"

(
    cd "${RUN_DIR}"
    srun --kill-on-bad-exit=1 -n "${SLURM_NTASKS:-8}" -c "${SLURM_CPUS_PER_TASK:-2}" \
        "${WARPX_EXE}" "${input}" \
        "gourbin.seed_schedule_path=${schedule}" \
        "rrea_electrons.source_schedule_file=${schedule}" \
        "gourbin.interaction_table_manifest=${PRODUCTION_MANIFEST}" \
        "gourbin.interaction_table_manifest_sha256=${PRODUCTION_MANIFEST_SHA}" \
        "gourbin.output_dir=${RUN_DIR}" \
        > stdout.txt 2> stderr.txt
)

grep -q "Gourbin RREA coupling initialized: implicit conductivity Poisson" "${RUN_DIR}/stdout.txt"
grep -q "Gourbin RREA replacing WarpX electrostatic Poisson" "${RUN_DIR}/stdout.txt"
test -s "${RUN_DIR}/gourbin_reduced.csv"

date
echo "Final case output: ${RUN_DIR}"
