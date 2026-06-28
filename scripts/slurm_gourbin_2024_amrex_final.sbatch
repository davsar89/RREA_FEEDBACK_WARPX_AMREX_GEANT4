#!/usr/bin/env bash
#SBATCH --job-name=gourbin_amrex_final
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=runs_gourbin_2024/slurm/gourbin_amrex_final_%j.out
#SBATCH --error=runs_gourbin_2024/slurm/gourbin_amrex_final_%j.err

set -euo pipefail

REPO_ROOT="${REPO_ROOT:-$PWD}"
cd "${REPO_ROOT}"

if [[ -z "${GOURBIN_WARPX_EXE:-}" || ! -x "${GOURBIN_WARPX_EXE}" ]]; then
    echo "Refusing OLIVIA run: set executable GOURBIN_WARPX_EXE." >&2
    exit 20
fi

TEMPLATE_DIR="${GOURBIN_TEMPLATE_DIR:-cases/gourbin_2024/amrex_final_templates}"
OUTPUT_DIR="${GOURBIN_OUTPUT_DIR:-runs_gourbin_2024/amrex_final_${SLURM_JOB_ID:-manual}}"
mkdir -p runs_gourbin_2024/slurm "${OUTPUT_DIR}"

python scripts/generate_gourbin_amrex_final_templates.py \
    --output-dir "${TEMPLATE_DIR}"

python scripts/validate_gourbin_amrex_final_requirements.py \
    --template-dir "${TEMPLATE_DIR}"

mapfile -t inputs < <(find "${TEMPLATE_DIR}" -mindepth 2 -maxdepth 2 -name inputs | sort)
if [[ "${#inputs[@]}" -ne 9 ]]; then
    echo "Expected 9 AMReX final input decks, found ${#inputs[@]}" >&2
    exit 22
fi

for input in "${inputs[@]}"; do
    case_id="$(basename "$(dirname "${input}")")"
    run_dir="${OUTPUT_DIR}/${case_id}"
    mkdir -p "${run_dir}"
    abs_input="$(realpath "${input}")"
    cp "${abs_input}" "${run_dir}/inputs.used"
    echo "Running ${case_id} with ${SLURM_NTASKS:-1} MPI ranks in ${run_dir}"
    (
        cd "${run_dir}"
        srun --kill-on-bad-exit=1 -n "${SLURM_NTASKS:-1}" \
            "${GOURBIN_WARPX_EXE}" "${abs_input}" \
            gourbin.output_dir="${run_dir}"
    )
done
