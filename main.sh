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

# ===========================================
# Ligand Clustering
# ===========================================
echo "============================================"
echo "Starting ligand clustering..."
echo "============================================"
if python3 clustering/compound_clustering.py; then
    echo "Ligand clustering complete."
else
    echo "WARNING: Ligand clustering failed (possibly out of memory)."
    echo "Continuing with saved cluster_representatives.csv"
fi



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

# ============================================
# Docking
# ============================================
echo "============================================"
echo "Starting AutoDock Vina Docking Pipeline"
echo "============================================"

echo "Step 1: Preparing ligands (SMILES → PDBQT)..."
python3 autodock/prepare_ligands.py

echo ""
echo "Step 2: Preparing receptors (PDB → PDBQT)..."
python3 autodock/file_conversion.py

echo ""
echo "Step 3: Running AutoDock Vina docking..."
echo "This may take a long time depending on the number of ligands and receptors."
python3 autodock/docking.py

echo ""
echo "Step 4: Summarizing docking results..."
python3 autodock/summarize_docking.py

echo ""
echo "============================================"
echo "Docking pipeline complete!"
echo "Results saved in autodock/docking_results/"
echo "Summary saved in autodock/vina_scores.csv"
echo "============================================"


