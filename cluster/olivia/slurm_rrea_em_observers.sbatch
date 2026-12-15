#!/usr/bin/env bash
#SBATCH --job-name=g_em_obs
#SBATCH --account=nn9526k
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_em_obs_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/rrea_em_obs_%j.err

# Host-side Huygens/Love reduction: the three observer series the multiband
# figure draws its waveform and spectrum panels from. It runs where the
# multi-GB rrea_em_boundary.bin lives; only the small per-observer CSVs travel.
#
# Kept out of the render sbatch deliberately: that job is ~35 min and this one
# is hours, so coupling them would make every video preview unaffordable.
#   EM_INPUT_DIR     capture dir holding rrea_em_boundary.bin (required)
#   EM_TIME_STRIDE   output cadence in record steps (default 4 = 10 ns at
#                    dt 2.5 ns; Nyquist 50 MHz against a 300 kHz LF band edge
#                    and the 0.5/5 MHz EFCM digitizer Nyquists)
#   EM_AZIMUTH       azimuthal quadrature nodes, off-axis observers only; each
#                    is checked against 2N nodes via a half-shifted N-node pass
#                    and the relative difference recorded in the metadata (2x
#                    the quadrature cost)
#   RADIO_PYTHON     Python with NumPy and Numba (default python3)
#   EM_OBSERVERS     which of the three to run (default all); one observer at a
#                    coarse stride is how you calibrate wall time before
#                    committing to the full reduction
#
# The geometry of each tag is OBSERVERS in compute_rrea_em_radio.py. The nadir
# observer takes the exact-axis path, where every ring has one retarded time
# and no azimuthal quadrature is needed.

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a
module load matplotlib/3.10.3-gfbf-2025a

REMOTE_ROOT="${REMOTE_ROOT:-/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke}"
REPO_ROOT="${REPO_ROOT:-${REMOTE_ROOT}/repo_amrex_latest}"
RADIO_PYTHON="${RADIO_PYTHON:-python3}"
export NUMBA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export NUMBA_THREADING_LAYER=omp
export OPENBLAS_NUM_THREADS=1
: "${EM_INPUT_DIR:?set EM_INPUT_DIR to the capture directory}"
EM_TIME_STRIDE="${EM_TIME_STRIDE:-4}"
EM_AZIMUTH="${EM_AZIMUTH:-256}"
EM_OBSERVERS="${EM_OBSERVERS:-ground aircraft nadir}"
OUT_DIR="${EM_INPUT_DIR}/rrea_video"
cd "${REPO_ROOT}"

echo "EM observer job ${SLURM_JOB_ID:-manual} on $(hostname)"
echo "EM_INPUT_DIR=${EM_INPUT_DIR} stride=${EM_TIME_STRIDE} azimuth=${EM_AZIMUTH}"
ls -l "${EM_INPUT_DIR}/rrea_em_boundary.bin"

for tag in ${EM_OBSERVERS}; do
    echo "=== observer ${tag} ==="
    "${RADIO_PYTHON}" scripts/compute_rrea_em_radio.py "${EM_INPUT_DIR}" \
        --observer "${tag}" \
        --azimuth-samples "${EM_AZIMUTH}" \
        --convergence-check \
        --time-stride "${EM_TIME_STRIDE}"
done

ls -l "${OUT_DIR}"/rrea_em_observer_*.csv
date
