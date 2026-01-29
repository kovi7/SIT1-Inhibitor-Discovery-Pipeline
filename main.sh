#!/usr/bin/env bash
set -euo pipefail


# ============================================
# DrugBank Download, SMILES Extraction, Lipinski Filtering
# ============================================
echo "============================================"
echo "Downloading DrugBank Open Data ZIP"
python3 all_drugbank_compounds/extract_smiles.py
echo "Extracted SMILES from DrugBank SDF."
echo "Running Lipinski filtering"
python3 lipinski_filtering/lipinski_filtering.py
echo "Lipinski filtering complete."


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
read -p "Press ENTER to confirm..."
python conformations/select_conf_for_pockets_det.py SLC6A20_v1
python conformations/select_conf_for_pockets_det.py SLC6A20_v2
## output in conformations/final/


# ============================================
# Pockets
# ============================================
python3 pockets/pocket_detection_fpocket.py
python3 pockets/pocket_detection_p2rank.py
echo "Manually add all pocket predictions from DoGSite3"
read -p "Press ENTER to confirm..."

python3 pockets/merge_pockets.py
