#!/usr/bin/env bash
#SBATCH --job-name=gourbin_v3_pilot
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=01:30:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_pilot_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_v3_pilot_%j.err

set -euo pipefail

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

OUT="${REMOTE_ROOT}/runs/gourbin_v3_two_rate_pilot_${SLURM_JOB_ID:-manual}"
PILOT_MAX_STEP="${PILOT_MAX_STEP:-200}"
PILOT_STOP_TIME="${PILOT_STOP_TIME:-5.0e-7}"
PILOT_DIAG_INTERVAL="${PILOT_DIAG_INTERVAL:-10}"
PILOT_CASES=(${PILOT_CASES:-rate_2.94e13 rate_2.94e21})
SOURCE_COMMIT="$(cat "${REPO_ROOT}/CODEX_SOURCE_COMMIT" 2>/dev/null || git -C "${REPO_ROOT}" rev-parse HEAD)"
EXECUTABLE_SHA256="$(sha256sum "${WARPX_EXE}" | awk '{print $1}')"
SELECTED_TABLE_SHA_ACTUAL="$(sha256sum "${SELECTED_TABLE_MANIFEST}" | awk '{print $1}')"

mkdir -p "${OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "PILOT_CASES=${PILOT_CASES[*]}"
echo "SELECTED_PHYSICS_MANIFEST=${SELECTED_PHYSICS_MANIFEST}"
echo "SELECTED_TABLE_MANIFEST=${SELECTED_TABLE_MANIFEST}"
echo "SELECTED_TABLE_MANIFEST_SHA256=${SELECTED_TABLE_MANIFEST_SHA256}"
if [[ "${SELECTED_TABLE_SHA_ACTUAL}" != "${SELECTED_TABLE_MANIFEST_SHA256}" ]]; then
    echo "Unexpected selected v3 manifest SHA: ${SELECTED_TABLE_SHA_ACTUAL}" >&2
    exit 4
fi
echo "Prepare-only reminder: read OLIVIA docs, run cost, and obtain explicit approval before submission."

test -x "${WARPX_EXE}"

"${PYTHON_BIN}" -m py_compile \
    scripts/gourbin_final_selector.py \
    scripts/generate_gourbin_amrex_final_templates.py \
    scripts/validate_gourbin_amrex_final_requirements.py \
    scripts/analyze_gourbin_self_field_collapse.py \
    scripts/summarize_gourbin_self_field_final.py \
    gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py

"${PYTHON_BIN}" gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py \
    "${SELECTED_TABLE_MANIFEST}"
"${PYTHON_BIN}" scripts/generate_gourbin_amrex_final_templates.py \
    --selected-physics-manifest "${SELECTOR}"
"${PYTHON_BIN}" scripts/validate_gourbin_amrex_final_requirements.py \
    --stage pilot \
    --selected-physics-manifest "${SELECTOR}" \
    --template-dir "${SELECTED_TEMPLATE_DIR}"

TEMPLATE_MANIFEST="${SELECTED_TEMPLATE_DIR}/amrex_final_template_manifest.json"
TEMPLATE_MANIFEST_SHA256="$(sha256sum "${TEMPLATE_MANIFEST}" | awk '{print $1}')"

for case_id in "${PILOT_CASES[@]}"; do
    input="${SELECTED_TEMPLATE_DIR}/${case_id}/inputs"
    schedule="${REPO_ROOT}/cases/gourbin_2024/seed_schedules/${case_id}_seed_schedule.csv"
    run_dir="${OUT}/${case_id}"
    mkdir -p "${run_dir}"
    test -s "${input}"
    test -s "${schedule}"
    cp "${input}" "${run_dir}/inputs.used"
    cp "${TEMPLATE_MANIFEST}" "${run_dir}/amrex_final_template_manifest.used.json"
    cp "${SELECTED_TABLE_MANIFEST}" "${run_dir}/table_manifest.used.json"
    input_sha256="$(sha256sum "${run_dir}/inputs.used" | awk '{print $1}')"
    echo "Running v3 pilot ${case_id}"
    (
        cd "${run_dir}"
        srun --kill-on-bad-exit=1 -n "${SLURM_NTASKS:-4}" -c "${SLURM_CPUS_PER_TASK:-2}" \
            "${WARPX_EXE}" "${input}" \
            "max_step=${PILOT_MAX_STEP}" \
            "stop_time=${PILOT_STOP_TIME}" \
            "gourbin.diag_interval=${PILOT_DIAG_INTERVAL}" \
            "gourbin.seed_schedule_path=${schedule}" \
            "rrea_electrons.source_schedule_file=${schedule}" \
            "gourbin.interaction_table_manifest=${SELECTED_TABLE_MANIFEST}" \
            "gourbin.interaction_table_manifest_sha256=${SELECTED_TABLE_MANIFEST_SHA256}" \
            "gourbin.output_dir=${run_dir}" \
            > stdout.txt 2> stderr.txt
    )
    grep -q "Gourbin RREA coupling initialized: implicit conductivity Poisson" "${run_dir}/stdout.txt"
    grep -q "Gourbin RREA replacing WarpX electrostatic Poisson" "${run_dir}/stdout.txt"
    test -s "${run_dir}/gourbin_reduced.csv"
    tail -n 1 "${run_dir}/gourbin_reduced.csv" > "${run_dir}/last_reduced_row.csv"
    cat > "${run_dir}/run_provenance.json" <<JSON
{
  "run_scope": "v3_pilot",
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
  "slurm_array_job_id": "${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-manual}}",
  "slurm_array_family": "v3_pilot_${SLURM_JOB_ID:-manual}",
  "command_line": "srun ${WARPX_EXE} ${input}",
  "submitted_as_prepare_only": true
}
JSON
done

"${PYTHON_BIN}" scripts/analyze_gourbin_self_field_collapse.py "${OUT}" \
    --selected-physics-manifest "${SELECTOR}" \
    --strict-final \
    --expected-source-commit "${SOURCE_COMMIT}" \
    --expected-executable-sha256 "${EXECUTABLE_SHA256}" \
    --expected-template-manifest-sha256 "${TEMPLATE_MANIFEST_SHA256}" \
    --expected-slurm-family "v3_pilot_${SLURM_JOB_ID:-manual}" \
    --output-dir "${OUT}/self_field_analysis"

cat > "${OUT}/v3_two_rate_pilot_summary.json" <<JSON
{
  "status": "passed_candidate_requires_review",
  "scope": "v3_photon_feedback_two_rate_pilot_not_final_array",
  "job_id": "${SLURM_JOB_ID:-manual}",
  "cases": ["${PILOT_CASES[0]}", "${PILOT_CASES[1]}"],
  "output_dir": "${OUT}",
  "selected_physics_manifest_sha256": "${SELECTED_PHYSICS_MANIFEST_SHA256}",
  "table_manifest_sha256": "${SELECTED_TABLE_MANIFEST_SHA256}",
  "template_manifest_sha256": "${TEMPLATE_MANIFEST_SHA256}",
  "source_commit": "${SOURCE_COMMIT}",
  "executable_sha256": "${EXECUTABLE_SHA256}"
}
JSON

date
echo "v3 two-rate pilot output: ${OUT}"
