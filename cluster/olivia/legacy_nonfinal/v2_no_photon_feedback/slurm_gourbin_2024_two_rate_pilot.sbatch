#!/usr/bin/env bash
#SBATCH --job-name=gourbin_2rate
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_2rate_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_2rate_%j.err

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

OUT="${REMOTE_ROOT}/runs/gourbin_two_rate_pilot_${SLURM_JOB_ID}"
TEMPLATE_DIR="${REPO_ROOT}/cases/gourbin_2024/amrex_final_templates"
PRODUCTION_MANIFEST="${REPO_ROOT}/gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json"
PRODUCTION_MANIFEST_SHA="$(sha256sum "${PRODUCTION_MANIFEST}" | awk '{print $1}')"
EXPECTED_PRODUCTION_MANIFEST_SHA="9a4160e310dd9c542816af8ff83e49d7e8018897c7e47757df6a550f5327e61d"
PILOT_MAX_STEP="${PILOT_MAX_STEP:-20}"
PILOT_STOP_TIME="${PILOT_STOP_TIME:-3.34e-09}"
PILOT_DIAG_INTERVAL="${PILOT_DIAG_INTERVAL:-1}"
PILOT_CASES=(${PILOT_CASES:-rate_2.94e13 rate_2.94e21})

mkdir -p "${OUT}" "${REMOTE_ROOT}/logs"
cd "${REPO_ROOT}"

echo "Job ${SLURM_JOB_ID:-manual} on $(hostname)"
date
echo "REPO_ROOT=${REPO_ROOT}"
echo "WARPX_EXE=${WARPX_EXE}"
echo "OUT=${OUT}"
echo "PILOT_CASES=${PILOT_CASES[*]}"
echo "PRODUCTION_MANIFEST=${PRODUCTION_MANIFEST}"
echo "PRODUCTION_MANIFEST_SHA=${PRODUCTION_MANIFEST_SHA}"
if [[ "${PRODUCTION_MANIFEST_SHA}" != "${EXPECTED_PRODUCTION_MANIFEST_SHA}" ]]; then
    echo "Unexpected v2 manifest SHA: ${PRODUCTION_MANIFEST_SHA}" >&2
    exit 4
fi
echo "Reminder: read OLIVIA docs, copy git archive HEAD, and run cost before submitting."

test -x "${WARPX_EXE}"

"${PYTHON_BIN}" -m py_compile \
    scripts/generate_gourbin_amrex_final_templates.py \
    scripts/validate_gourbin_amrex_final_requirements.py \
    scripts/validate_gourbin_production_tables.py \
    scripts/analyze_gourbin_self_field_collapse.py \
    gourbin_rrea_mc_pic_v2_table_set/scripts/validate_rrea_mc_pic_v2_tables.py

"${PYTHON_BIN}" gourbin_rrea_mc_pic_v2_table_set/scripts/validate_rrea_mc_pic_v2_tables.py \
    gourbin_rrea_mc_pic_v2_table_set
"${PYTHON_BIN}" scripts/generate_gourbin_amrex_final_templates.py \
    --output-dir "${TEMPLATE_DIR}" \
    --interaction-table-manifest "${PRODUCTION_MANIFEST}"
"${PYTHON_BIN}" scripts/validate_gourbin_amrex_final_requirements.py \
    --template-dir "${TEMPLATE_DIR}"

for case_id in "${PILOT_CASES[@]}"; do
    input="${TEMPLATE_DIR}/${case_id}/inputs"
    schedule="${REPO_ROOT}/cases/gourbin_2024/seed_schedules/${case_id}_seed_schedule.csv"
    run_dir="${OUT}/${case_id}"
    mkdir -p "${run_dir}"
    test -s "${input}"
    test -s "${schedule}"
    cp "${input}" "${run_dir}/inputs.used"
    echo "Running pilot ${case_id}"
    (
        cd "${run_dir}"
        srun --kill-on-bad-exit=1 -n "${SLURM_NTASKS:-4}" -c "${SLURM_CPUS_PER_TASK:-2}" \
            "${WARPX_EXE}" "${input}" \
            "max_step=${PILOT_MAX_STEP}" \
            "stop_time=${PILOT_STOP_TIME}" \
            "gourbin.diag_interval=${PILOT_DIAG_INTERVAL}" \
            "gourbin.seed_schedule_path=${schedule}" \
            "rrea_electrons.source_schedule_file=${schedule}" \
            "gourbin.interaction_table_manifest=${PRODUCTION_MANIFEST}" \
            "gourbin.interaction_table_manifest_sha256=${PRODUCTION_MANIFEST_SHA}" \
            "gourbin.output_dir=${run_dir}" \
            > stdout.txt 2> stderr.txt
    )
    grep -q "Gourbin RREA coupling initialized: implicit conductivity Poisson" "${run_dir}/stdout.txt"
    grep -q "Gourbin RREA replacing WarpX electrostatic Poisson" "${run_dir}/stdout.txt"
    test -s "${run_dir}/gourbin_reduced.csv"
done

"${PYTHON_BIN}" scripts/analyze_gourbin_self_field_collapse.py "${OUT}" \
    --output-dir "${OUT}/self_field_analysis"

cat > "${OUT}/two_rate_pilot_summary.json" <<JSON
{
  "status": "passed",
  "job_id": "${SLURM_JOB_ID:-manual}",
  "cases": ["${PILOT_CASES[0]}", "${PILOT_CASES[1]}"],
  "output_dir": "${OUT}",
  "manifest_sha256": "${PRODUCTION_MANIFEST_SHA}"
}
JSON

date
echo "Two-rate pilot output: ${OUT}"
