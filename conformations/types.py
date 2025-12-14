"""
Classify cluster_*.pdb by RMSD to three reference states:
- 8I91 (occluded)
- 8WM3 (inward-open)
- SIT1_Model_OO (outward-open)

Usage inside PyMOL (GUI):
    run classify_clusters.py
    classify_clusters /path/to/system_dir

Usage from terminal (no GUI):
    pymol -qc classify_clusters.py -- /path/to/system_dir
"""

import os
import glob
import csv
import sys
from pathlib import Path
from pymol import cmd

# === CONFIG: paths and filenames (relative) ===
REF_DIR      = "../../pockets/res"     # folder with reference PDBs
REF_OCC_PDB  = "8I91_one_chain.pdb"    # occluded
REF_IN_PDB   = "8WM3_one_chain.pdb"    # inward-open
REF_OO_PDB   = "SIT1_Model_OO.pdb"     # outward-open model

CLUSTER_DIR  = "gromacs/cluster_reps"     # folder with cluster_*.pdb (relative to system_dir)
OUTPUT_CSV   = "cluster_rmsd_states.csv"  # CSV filename (saved in system_dir)


def classify_clusters(system_dir="."):
    """
    system_dir: directory that contains 'gromacs/' (with cluster_reps/)
    """
    # ---- resolve base paths ----
    system_dir = Path(system_dir).expanduser().resolve()
    ref_dir = (system_dir / REF_DIR).resolve()

    cluster_dir = system_dir / CLUSTER_DIR
    output_csv = system_dir / OUTPUT_CSV

    print(f"System dir : {system_dir}")
    print(f"Cluster dir: {cluster_dir}")
    print(f"Ref dir    : {ref_dir}")
    print(f"Output CSV : {output_csv}")

    # ---- full paths to reference PDBs ----
    ref_occ_path = ref_dir / REF_OCC_PDB
    ref_in_path  = ref_dir / REF_IN_PDB
    ref_oo_path  = ref_dir / REF_OO_PDB

    for p in [ref_occ_path, ref_in_path, ref_oo_path]:
        if not p.is_file():
            raise FileNotFoundError(f"Reference PDB not found: {p}")

    if not cluster_dir.is_dir():
        raise FileNotFoundError(f"Cluster directory not found: {cluster_dir}")

    # ---- load reference structures ----
    print("Loading reference structures...")
    cmd.load(str(ref_occ_path), "ref_occ")
    cmd.load(str(ref_in_path),  "ref_in")
    cmd.load(str(ref_oo_path),  "ref_oo")

    # use only C-alpha atoms for RMSD
    sel_occ = "ref_occ and name CA"
    sel_in  = "ref_in  and name CA"
    sel_oo  = "ref_oo  and name CA"

    # ---- find cluster_*.pdb files ----
    pattern = str(cluster_dir / "cluster_*.pdb")
    cluster_files = sorted(glob.glob(pattern))

    if not cluster_files:
        print(f"No cluster_*.pdb files found in {cluster_dir}")
        return

    print(f"Found {len(cluster_files)} cluster files")

    # ---- open CSV and compute RMSDs ----
    with output_csv.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            [
                "cluster",           # e.g. cluster_000
                "rmsd_occluded",     # RMSD vs 8I91_one_chain.pdb
                "rmsd_inward_open",  # RMSD vs 8WM3_one_chain.pdb
                "rmsd_outward_open", # RMSD vs SIT1_Model_OO.pdb
                "assigned_state",    # occluded_like / inward_open_like / outward_open_like
            ]
        )

        for pdb_path in cluster_files:
            obj_name = os.path.splitext(os.path.basename(pdb_path))[0]
            print(f"Processing {obj_name} ...")

            cmd.load(pdb_path, obj_name)
            sel_clu = f"{obj_name} and name CA"

            # align returns a tuple; [0] is the RMSD value
            rms_occ = cmd.align(sel_clu, sel_occ)[0]
            rms_in  = cmd.align(sel_clu, sel_in)[0]
            rms_oo  = cmd.align(sel_clu, sel_oo)[0]

            # assign closest state
            if rms_oo <= rms_occ and rms_oo <= rms_in:
                state = "outward_open_like"
            elif rms_occ <= rms_in:
                state = "occluded_like"
            else:
                state = "inward_open_like"

            writer.writerow([obj_name, rms_occ, rms_in, rms_oo, state])

            cmd.delete(obj_name)

    print(f"\nDone. Results written to: {output_csv}")


# ---- PyMOL command wrapper (for GUI use) ----
def classify_clusters_cmd(system_dir="."):
    """
    Call from PyMOL as:
        classify_clusters /path/to/system_dir
    """
    classify_clusters(system_dir=system_dir)


cmd.extend("classify_clusters", classify_clusters_cmd)


# ---- entry point for 'pymol -qc classify_clusters.py -- system_dir' ----
def main():
    argv = sys.argv[1:]
    if len(argv) >= 1:
        system_dir = argv[0]
    else:
        system_dir = "."
    classify_clusters(system_dir=system_dir)


def __init_plugin__(app=None):
    main()


if __name__ == "__main__":
    main()
