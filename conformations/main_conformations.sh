#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   ./main_conformations.sh SLC6A20_v1 [cutoff_nm] [--with-bioemu] [--num-samples N]
#   ./main_conformations.sh SLC6A20_v2 [cutoff_nm] [--with-bioemu] [--num-samples N]

if [ "$#" -lt 1 ]; then
  echo "Usage: $0 {SLC6A20_v1|SLC6A20_v2} [cutoff_nm] [--with-bioemu] [--num-samples N]" >&2
  exit 1
fi

PROT="$1"
shift

case "$PROT" in
  SLC6A20_v1|SLC6A20_v2)
    ;;
  *)
    echo "ERROR: protein must be SLC6A20_v1 or SLC6A20_v2" >&2
    exit 1
    ;;
esac

CUTOFF="0.15"          # nm
RUN_BIOEMU=0
NUM_SAMPLES=1000

while [ "$#" -gt 0 ]; do
  case "$1" in
    --with-bioemu)
      RUN_BIOEMU=1
      shift
      ;;
    --num-samples)
      if [ "$#" -lt 2 ]; then
        echo "ERROR: --num-samples requires a value" >&2
        exit 1
      fi
      NUM_SAMPLES="$2"
      shift 2
      ;;
    *)
      CUTOFF="$1"
      shift
      ;;
  esac
done

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SYS_DIR="${ROOT_DIR}/${PROT}"

if [ ! -d "$SYS_DIR" ]; then
  echo "ERROR: directory not found: $SYS_DIR" >&2
  exit 1
fi

# ============================================
# Optional step 0: BioEmu (GPU)
# ============================================
if [ "$RUN_BIOEMU" -eq 1 ]; then
  FASTA="${ROOT_DIR}/${PROT}.fasta"
  if [ ! -f "$FASTA" ]; then
    echo "ERROR: FASTA not found for BioEmu: $FASTA" >&2
    echo "Place ${PROT}.fasta in ${ROOT_DIR} if you want to regenerate conformations." >&2
    exit 1
  fi

  echo "=== [$PROT] Step 0: BioEmu sampling (num_samples = $NUM_SAMPLES) ==="
  python "${ROOT_DIR}/run_bioemu.py" "$FASTA" --num-samples "$NUM_SAMPLES"
  echo
fi

TOP="${SYS_DIR}/topology.pdb"
XTC="${SYS_DIR}/samples.xtc"

if [ ! -f "$TOP" ] || [ ! -f "$XTC" ]; then
  echo "ERROR: topology.pdb or samples.xtc missing in ${SYS_DIR}" >&2
  echo "Either run BioEmu with --with-bioemu or make sure these files exist." >&2
  exit 1
fi

# ============================================
# Step 1: clustering with GROMACS
# ============================================
echo "=== [$PROT] Step 1: GROMACS clustering (cutoff = $CUTOFF nm) ==="
bash "${ROOT_DIR}/run_clustering.sh" "$SYS_DIR" "$CUTOFF"

# ============================================
# Step 2: classification by RMSD (PyMOL + classify.py)
# ============================================
echo
echo "=== [$PROT] Step 2: RMSD classification with PyMOL ==="
pymol -qc "${ROOT_DIR}/classify.py" -- "$SYS_DIR"

echo
echo "==============================================================="
echo "Manual QC NOW REQUIRED for $PROT"
echo
echo "1) Open in PyMOL:"
echo "       ${SYS_DIR}/gromacs/cluster_reps/cluster_*.pdb"
echo "   Inspect conformations and delete obviously unrealistic ones."
echo
echo "2) When you are done, mark QC as completed by running:"
echo "       touch ${SYS_DIR}/gromacs/MANUAL_QC_DONE"
echo
echo "3) Only after that, prepare pocket inputs with:"
echo "       cd \"${ROOT_DIR}\""
echo "       python select_pocket_conformations.py ${PROT}"
echo "==============================================================="
