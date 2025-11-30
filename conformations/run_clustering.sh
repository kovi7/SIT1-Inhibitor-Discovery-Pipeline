#!/usr/bin/env bash
set -euo pipefail

# ===== USAGE CHECK =====
# Usage: ./run_clustering.sh /path/to/dir_with_samples [cutoff_nm]
if [ "$#" -lt 1 ]; then
  echo "Usage: $0 /path/to/dir_with_samples [cutoff_nm]" >&2
  exit 1
fi

# ===== INPUTS =====
DIR="$1"            # directory containing topology.pdb and samples.xtc
CUTOFF="${2:-0.15}"         # cutoff in nm (default: 0.15 nm ~ 1.5 Å)

# Resolve absolute path to the system directory
SYS_DIR=$(readlink -f "$DIR")

TOP_ABS="$SYS_DIR/topology.pdb"
TRJ_ABS="$SYS_DIR/samples.xtc"
OUTDIR="$SYS_DIR/gromacs"

echo "System dir : $SYS_DIR"
echo "Topology   : $TOP_ABS"
echo "Trajectory : $TRJ_ABS"
echo "Output dir : $OUTDIR"
echo "Cutoff     : $CUTOFF nm"

# ===== BASIC SANITY CHECKS =====
if [ ! -f "$TOP_ABS" ]; then
  echo "ERROR: topology.pdb not found in $SYS_DIR" >&2
  exit 1
fi

if [ ! -f "$TRJ_ABS" ]; then
  echo "ERROR: samples.xtc not found in $SYS_DIR" >&2
  exit 1
fi

mkdir -p "$OUTDIR"

# ===== CLUSTERING (GROMOS ON C-alpha, OUTPUT = FULL PROTEIN) =====
#  - first "3"  -> C-alpha for least-squares fit + RMSD
#  - second "1" -> Protein for output (full structures for docking)
printf "3\n1\n" | gmx cluster \
  -s "$TOP_ABS" \
  -f "$TRJ_ABS" \
  -method gromos \
  -cutoff "$CUTOFF" \
  -o "$OUTDIR/rmsd-clust.xpm" \
  -g "$OUTDIR/cluster.log" \
  -dist "$OUTDIR/rmsd-dist.xvg" \
  -sz "$OUTDIR/clust-size.xvg" \
  -clid "$OUTDIR/clust-id.xvg" \
  -cl "$OUTDIR/cluster_centers.pdb" \
  -clndx "$OUTDIR/clusters.ndx"

# ===== SPLIT cluster_centers.pdb (file with representatives models for each cluster) INTO SEPARATE PDB FILES =====
mkdir -p "$OUTDIR/cluster_reps"

csplit -s -z -f "$OUTDIR/cluster_reps/cluster_" -b "%03d.pdb" \
  "$OUTDIR/cluster_centers.pdb" '/^MODEL/' '{*}'

echo "Done!"
echo "Representative cluster structures are in: $OUTDIR/cluster_reps/"