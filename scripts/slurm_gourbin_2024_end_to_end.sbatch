#!/usr/bin/env bash
#SBATCH --job-name=gourbin2024_eval
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --mem=400G
#SBATCH --time=3-00:00:00
#SBATCH --output=runs_gourbin_2024/slurm/gourbin2024_eval_%j.out
#SBATCH --error=runs_gourbin_2024/slurm/gourbin2024_eval_%j.err

set -euo pipefail

REPO_ROOT="${REPO_ROOT:-$PWD}"
cd "${REPO_ROOT}"
mkdir -p runs_gourbin_2024/slurm results/gourbin_2024

# Keep threaded numeric libraries from silently oversubscribing the Slurm cgroup.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-128}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONUNBUFFERED=1

# OLIVIA's default Python stack may not include Matplotlib, which is required
# for the final plot/report stage.  Load a site module when available; callers
# can set MATPLOTLIB_MODULE=skip to manage the environment themselves.
if [[ "${MATPLOTLIB_MODULE:-matplotlib/3.10.3-gfbf-2025a}" != "skip" ]]; then
    if [[ -f /etc/profile.d/modules.sh ]]; then
        # shellcheck disable=SC1091
        source /etc/profile.d/modules.sh
    fi
    if command -v module >/dev/null 2>&1; then
        module load "${MATPLOTLIB_MODULE:-matplotlib/3.10.3-gfbf-2025a}" || true
    fi
fi

# Activate the user's WarpX/PyWarpX environment when it is available.  The
# pipeline itself only requires Python, NumPy, and Matplotlib for the reduced
# final evaluation; the native pilots additionally require PyWarpX.
if command -v conda >/dev/null 2>&1; then
    set +u
    eval "$(conda shell.bash hook)"
    conda activate "${CONDA_ENV:-warpx-rrea}" || true
    set -u
fi

RUN_NATIVE_PILOTS="${RUN_NATIVE_PILOTS:-1}"
RUN_NATIVE_N2O2_SMOKE="${RUN_NATIVE_N2O2_SMOKE:-1}"
PHYSICS_FIDELITY="${PHYSICS_FIDELITY:-auto}"
OUTPUT_DIR="${OUTPUT_DIR:-results/gourbin_2024/final_evaluation_${SLURM_JOB_ID:-manual}}"
NATIVE_OUTPUT_DIR="${NATIVE_OUTPUT_DIR:-runs_gourbin_2024/native_feedback_final_pilots_${SLURM_JOB_ID:-manual}}"

args=(
    scripts/gourbin_2024_end_to_end.py
    --output-dir "${OUTPUT_DIR}"
    --native-output-dir "${NATIVE_OUTPUT_DIR}"
    --physics-fidelity "${PHYSICS_FIDELITY}"
    --max-active-electron-mps "${MAX_ACTIVE_ELECTRON_MPS:-10000}"
    --max-active-photon-mps "${MAX_ACTIVE_PHOTON_MPS:-10000}"
    --max-active-positron-mps "${MAX_ACTIVE_POSITRON_MPS:-10000}"
    --max-seed-macro-particles "${MAX_SEED_MACRO_PARTICLES:-10000}"
    --dt-ns "${DT_NS:-2.5}"
    --collision-substeps "${COLLISION_SUBSTEPS:-1}"
    --snapshot-rate "${SNAPSHOT_RATE:-2.94e21}"
    --snapshot-count "${SNAPSHOT_COUNT:-9}"
)

if [[ -n "${RATES:-}" ]]; then
    # Space-separated list, for example: RATES="2.94e13 2.94e21".
    read -r -a rate_args <<< "${RATES}"
    args+=(--rates "${rate_args[@]}")
fi

if [[ "${RUN_NATIVE_PILOTS}" == "1" ]]; then
    args+=(--run-native-pilots)
fi
if [[ "${RUN_NATIVE_N2O2_SMOKE}" == "1" ]]; then
    args+=(--run-native-n2o2-smoke)
fi

python "${args[@]}"
