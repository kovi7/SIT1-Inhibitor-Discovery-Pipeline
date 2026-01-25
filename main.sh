#!/usr/bin/env bash
set -euo pipefail

# ============================================
# Conformations
# ============================================
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROTEINS=("SLC6A20_v1" "SLC6A20_v2")

for PROT in "${PROTEINS[@]}"; do
  echo "============================================"
  echo "Running conformations pipeline for ${PROT}"
  echo "============================================"
  bash "${ROOT_DIR}/conformations/main_conformations.sh" "${PROT}" #optionally --with-bioemu (but it requires GPU)
  echo
done

echo "All conformations runs finished for SLC6A20_v1 and SLC6A20_v2."
echo "Next steps (per protein):"
echo "  1) Manually inspect and clean gromacs/cluster_reps/"
echo "  2) touch gromacs/MANUAL_QC_DONE"
python conformations/select_conf_for_pockets_det.py SLC6A20_v1
python conformations/select_conf_for_pockets_det.py SLC6A20_v2
