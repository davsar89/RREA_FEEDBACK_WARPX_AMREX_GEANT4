#!/usr/bin/env bash
#SBATCH --job-name=gourbin_v3_final
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=2
#SBATCH --mem=112G
#SBATCH --time=05:00:00
#SBATCH --array=0-8
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_final_%A_%a.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_final_%A_%a.err

set -euo pipefail

if [[ "${GOURBIN_V3_FINAL_APPROVED:-0}" != "1" ]]; then
    echo "Refusing v3 final array: set GOURBIN_V3_FINAL_APPROVED=1 only after OLIVIA docs, cost, v3 pilot, and review." >&2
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

SELECTOR="${REPO_ROOT}/cases/gourbin_2024/final_selected_physics_manifest.json"
eval "$("${PYTHON_BIN}" "${REPO_ROOT}/scripts/gourbin_final_selector.py" --selected-physics-manifest "${SELECTOR}" --format shell)"

CASE_IDS=(rate_2.94e13 rate_2.94e14 rate_2.94e15 rate_2.94e16 rate_2.94e17 rate_2.94e18 rate_2.94e19 rate_2.94e20 rate_2.94e21)
case_id="${CASE_IDS[${SLURM_ARRAY_TASK_ID:-0}]}"
ARRAY_ROOT="${GOURBIN_V3_FINAL_ARRAY_ROOT:-${REMOTE_ROOT}/runs/gourbin_v3_self_field_final_${SLURM_ARRAY_JOB_ID:-manual}}"
RUN_DIR="${ARRAY_ROOT}/${case_id}"
SOURCE_COMMIT="$(cat "${REPO_ROOT}/CODEX_SOURCE_COMMIT" 2>/dev/null || git -C "${REPO_ROOT}" rev-parse HEAD)"
EXECUTABLE_SHA256="$(sha256sum "${WARPX_EXE}" | awk '{print $1}')"
SELECTED_TABLE_SHA_ACTUAL="$(sha256sum "${SELECTED_TABLE_MANIFEST}" | awk '{print $1}')"
FINAL_DIAG_INTERVAL="${GOURBIN_V3_FINAL_DIAG_INTERVAL:-167}"

mkdir -p "${RUN_DIR}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

echo "Job ${SLURM_ARRAY_JOB_ID:-manual}.${SLURM_ARRAY_TASK_ID:-0} on $(hostname)"
date
echo "case_id=${case_id}"
echo "RUN_DIR=${RUN_DIR}"
echo "SELECTED_PHYSICS_MANIFEST=${SELECTED_PHYSICS_MANIFEST}"
echo "SELECTED_TABLE_MANIFEST=${SELECTED_TABLE_MANIFEST}"
echo "SELECTED_TABLE_MANIFEST_SHA256=${SELECTED_TABLE_MANIFEST_SHA256}"
if [[ "${SELECTED_TABLE_SHA_ACTUAL}" != "${SELECTED_TABLE_MANIFEST_SHA256}" ]]; then
    echo "Unexpected selected v3 manifest SHA: ${SELECTED_TABLE_SHA_ACTUAL}" >&2
    exit 4
fi
echo "Reminder: read OLIVIA docs, copy git archive HEAD, run cost, and submit this only after v3 pilot approval."

test -x "${WARPX_EXE}"

"${PYTHON_BIN}" gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py \
    "${SELECTED_TABLE_MANIFEST}"
"${PYTHON_BIN}" scripts/generate_gourbin_amrex_final_templates.py \
    --selected-physics-manifest "${SELECTOR}"
"${PYTHON_BIN}" scripts/validate_gourbin_amrex_final_requirements.py \
    --stage final-array \
    --selected-physics-manifest "${SELECTOR}" \
    --template-dir "${SELECTED_TEMPLATE_DIR}"

TEMPLATE_MANIFEST="${SELECTED_TEMPLATE_DIR}/amrex_final_template_manifest.json"
TEMPLATE_MANIFEST_SHA256="$(sha256sum "${TEMPLATE_MANIFEST}" | awk '{print $1}')"
input="${SELECTED_TEMPLATE_DIR}/${case_id}/inputs"
schedule="${REPO_ROOT}/cases/gourbin_2024/seed_schedules/${case_id}_seed_schedule.csv"
test -s "${input}"
test -s "${schedule}"
cp "${input}" "${RUN_DIR}/inputs.used"
cp "${TEMPLATE_MANIFEST}" "${RUN_DIR}/amrex_final_template_manifest.used.json"
cp "${SELECTED_TABLE_MANIFEST}" "${RUN_DIR}/table_manifest.used.json"
input_sha256="$(sha256sum "${RUN_DIR}/inputs.used" | awk '{print $1}')"

(
    cd "${RUN_DIR}"
    srun --kill-on-bad-exit=1 -n "${SLURM_NTASKS:-8}" -c "${SLURM_CPUS_PER_TASK:-2}" \
        "${WARPX_EXE}" "${input}" \
        "gourbin.seed_schedule_path=${schedule}" \
        "rrea_electrons.source_schedule_file=${schedule}" \
        "gourbin.interaction_table_manifest=${SELECTED_TABLE_MANIFEST}" \
        "gourbin.interaction_table_manifest_sha256=${SELECTED_TABLE_MANIFEST_SHA256}" \
        "gourbin.diag_interval=${FINAL_DIAG_INTERVAL}" \
        "diag1.intervals=${FINAL_DIAG_INTERVAL}" \
        "gourbin.output_dir=${RUN_DIR}" \
        > stdout.txt 2> stderr.txt
)

grep -q "Gourbin RREA coupling initialized: implicit conductivity Poisson" "${RUN_DIR}/stdout.txt"
grep -q "Gourbin RREA replacing WarpX electrostatic Poisson" "${RUN_DIR}/stdout.txt"
test -s "${RUN_DIR}/gourbin_reduced.csv"

cat > "${RUN_DIR}/run_provenance.json" <<JSON
{
  "run_scope": "v3_final_array",
  "case_id": "${case_id}",
  "selected_physics_manifest": "${SELECTED_PHYSICS_MANIFEST}",
  "selected_physics_manifest_sha256": "${SELECTED_PHYSICS_MANIFEST_SHA256}",
  "table_manifest": "${SELECTED_TABLE_MANIFEST}",
  "table_manifest_sha256": "${SELECTED_TABLE_MANIFEST_SHA256}",
  "table_class": "${SELECTED_TABLE_CLASS}",
  "transport_model": "${SELECTED_TRANSPORT_MODEL}",
  "template_manifest": "${TEMPLATE_MANIFEST}",
  "template_manifest_sha256": "${TEMPLATE_MANIFEST_SHA256}",
  "input_sha256": "${input_sha256}",
  "source_commit": "${SOURCE_COMMIT}",
  "executable_sha256": "${EXECUTABLE_SHA256}",
  "slurm_job_id": "${SLURM_JOB_ID:-manual}",
  "slurm_array_job_id": "${SLURM_ARRAY_JOB_ID:-manual}",
  "slurm_array_family": "v3_final_${SLURM_ARRAY_JOB_ID:-manual}",
  "command_line": "srun ${WARPX_EXE} ${input}",
  "submitted_with_explicit_final_approval": true
}
JSON

date
echo "v3 final case output: ${RUN_DIR}"
