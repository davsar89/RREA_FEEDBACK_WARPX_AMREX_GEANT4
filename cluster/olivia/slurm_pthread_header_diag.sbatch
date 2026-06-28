#!/usr/bin/env bash
#SBATCH --job-name=pthread_diag
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/pthread_diag_%j.out
#SBATCH --error=/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/pthread_diag_%j.err

set -euo pipefail

module --force purge >/dev/null 2>&1 || true
module load NRIS/CPU
module load foss/2025a

unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH INCLUDE OBJC_INCLUDE_PATH

work="${SLURM_TMPDIR:-/tmp}/pthread_diag_${SLURM_JOB_ID}"
mkdir -p "${work}"
cd "${work}"

cat > pthread_diag.cpp <<'CPP'
#include <pthread.h>
#include <condition_variable>

pthread_cond_t cond_a = PTHREAD_COND_INITIALIZER;
std::condition_variable cv;

int main() { return 0; }
CPP

echo "== Toolchain =="
which gcc g++ mpicxx
gcc --version | head -1
mpicxx --version | head -1
mpicxx -show

echo "== pthread macros =="
mpicxx -std=c++20 -pthread -E -dM pthread_diag.cpp | grep -E 'PTHREAD_COND_INITIALIZER|__GTHREAD_COND_INIT|__GLIBC__|__GLIBCXX__' || true

echo "== pthread include trace =="
mpicxx -std=c++20 -pthread -H -fsyntax-only pthread_diag.cpp 2>&1 | sed -n '1,160p'

echo "== direct compile =="
mpicxx -std=c++20 -pthread pthread_diag.cpp -o pthread_diag
./pthread_diag

echo "pthread diagnostic passed"
