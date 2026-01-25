import argparse
import csv
import shutil
from pathlib import Path

STATE_TAGS = {
    "outward_open_like": ("OO", "outward_open"),
    "occluded_like": ("OCC", "occluded"),
    "inward_open_like": ("IN", "inward_open"),
}

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Select cluster representatives for pocket detection directly from "
            "gromacs/cluster_reps, after manual QC, rename them consistently "
            "and write metadata"
        )
    )
    parser.add_argument(
        "protein",
        help="Protein system name, e.g. SLC6A20_v1 or SLC6A20_v2",
    )
    parser.add_argument(
        "--root",
        default=".",
        help="Root directory that contains the protein folder (default: current directory)",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=3,
        help="Number of top conformations per state to keep (default: 3)",
    )
    args = parser.parse_args()

    root = Path(args.root).expanduser().resolve()
    sys_dir = root / args.protein
    gmx_dir = sys_dir / "gromacs"
    cluster_dir = gmx_dir / "cluster_reps"
    csv_path = sys_dir / "cluster_rmsd_states.csv"
    qc_flag = gmx_dir / "MANUAL_QC_DONE"

    if not csv_path.is_file():
        raise SystemExit(f"ERROR: RMSD CSV not found: {csv_path}")

    if not cluster_dir.is_dir():
        raise SystemExit(f"ERROR: cluster directory not found: {cluster_dir}")

    if not qc_flag.exists():
        raise SystemExit(
            f"ERROR: manual QC not confirmed for {args.protein}.\n"
            f"Inspect {cluster_dir}/cluster_*.pdb in PyMOL, delete unrealistic ones,\n"
            f"then run:\n\n  touch {qc_flag}\n\n"
            "and rerun this script."
        )

    pdb_files = list(cluster_dir.glob("cluster_*.pdb"))
    if not pdb_files:
        raise SystemExit(
            f"ERROR: no cluster_*.pdb files left in {cluster_dir}.\n"
            "Did you delete everything during QC?"
        )

    with csv_path.open() as fh:
        rows = list(csv.DictReader(fh))

    by_cluster = {row["cluster"]: row for row in rows}

    for state, (tag, folder_name) in STATE_TAGS.items():
        candidates = []
        for pdb_path in pdb_files:
            cluster_name = pdb_path.stem  
            row = by_cluster.get(cluster_name)
            if row is None:
                continue
            if row.get("assigned_state") != state:
                continue

            if state == "outward_open_like":
                key_rmsd = float(row["rmsd_outward_open"])
            elif state == "occluded_like":
                key_rmsd = float(row["rmsd_occluded"])
            else: 
                key_rmsd = float(row["rmsd_inward_open"])

            candidates.append((key_rmsd, cluster_name, pdb_path, row))

        if not candidates:
            print(f"{args.protein}: no candidates found for state {state}, skipping.")
            continue

        candidates.sort(key=lambda t: t[0])

        if args.top_n is not None and args.top_n > 0:
            candidates = candidates[:args.top_n]

        out_dir = sys_dir / "pocket_conformations" / folder_name
        out_dir.mkdir(parents=True, exist_ok=True)

        for rank, (key_rmsd, cluster_name, pdb_path, row) in enumerate(candidates, start=1):
            out_name = f"{args.protein}_{tag}_{rank:02d}.pdb"
            dst = out_dir / out_name
            shutil.copy2(pdb_path, dst)

        print(
            f"{args.protein}: selected {len(candidates)} structures for state {state} "
            f"-> {out_dir}"
        )

if __name__ == "__main__":
    main()