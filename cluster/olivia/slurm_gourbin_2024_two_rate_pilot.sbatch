#!/usr/bin/env bash
#SBATCH --job-name=gourbin_v2_legacy_nonfinal

set -euo pipefail

cat >&2 <<'EOF'
This wrapper is quarantined legacy v2/no-photon-feedback material.
It is not an active final Gourbin 2024 path and must not be used to promote
science claims.

Active selector:
  cases/gourbin_2024/final_selected_physics_manifest.json

Active pilot wrapper:
  cluster/olivia/slurm_gourbin_v3_two_rate_pilot.sbatch
EOF
exit 64
