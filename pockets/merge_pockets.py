from rdkit import Chem
from Bio.PDB import PDBParser
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.cluster import DBSCAN
from collections import Counter
from dataclasses import dataclass, asdict
import json

PDB_FILES_PATH = "conformations/final"
MERGED_POCKETS = "pockets/res/_merged_pockets/"

@dataclass
class Pocket:
    id: int
    label: str
    min: np.ndarray  # shape (3,)
    max: np.ndarray  # shape (3,)
    center: np.ndarray  # shape (3,)

def merge_many_pockets(pockets: list[Pocket]) -> Pocket:
    mins = np.vstack([p.min for p in pockets])
    maxs = np.vstack([p.max for p in pockets])

    pocket_min = mins.min(axis=0)
    pocket_max = maxs.max(axis=0)
    pocket_center = (pocket_min + pocket_max) / 2.0

    return Pocket(id=None, label="+".join(p.label for p in pockets),
                  min=pocket_min, max=pocket_max, center=pocket_center)


def pdb_bbox_and_avg(pdb_path, residue_ids):
    """
    Compute the axis-aligned bounding box and centroid of selected residues
    from a PDB file.

    Parameters
    ----------
    pdb_path : str
        Path to the PDB file.
    residue_ids : iterable of str. None if all should be considered.
        Residue ids to include (e.g. ["563", "567"]).

    Returns
    -------
    mins : np.ndarray, shape (3,)
        Minimum coordinates (xmin, ymin, zmin).
    maxs : np.ndarray, shape (3,)
        Maximum coordinates (xmax, ymax, zmax).
    avg : np.ndarray, shape (3,)
        Mean coordinates (centroid) of the selected atoms.

    Raises
    ------
    ValueError
        If no atoms with the given residue names are found in the file.
    """
    if residue_ids:
        residue_ids = set(residue_ids)
    coords = []

    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                res_id = line[23:26].strip()
                if residue_ids and res_id not in residue_ids:
                    continue
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append([x, y, z])
    if not coords:
        raise ValueError("No atoms found for given residue names")

    coords = np.array(coords)
    mins = coords.min(axis=0)
    maxs = coords.max(axis=0)
    avg  = coords.mean(axis=0)
    return mins, maxs, avg


def get_dogsite3_pockets(folder_path):
    def get_pocket(file):
        pocket_id = None
        with open(file) as f:
            for line in f:
                if line.startswith("HEADER Pocket"):
                    pocket_id = line[16:].strip()
                    pocket_label = "dogsite3_" + pocket_id
                    break

        mins, maxs, avg = pdb_bbox_and_avg(file, None)
        return Pocket(id=pocket_id, label=pocket_label, center=avg, min=mins, max=maxs)
    
    pdb_files = list(Path(folder_path).glob("*.pdb"))
    pockets = []
    for pdb_file in pdb_files:
        pocket = get_pocket(pdb_file)
        pockets.append(pocket)
    return pockets
    

def get_fpocket_pockets(folder_path):
    def get_pocket(file):
        pocket_id = file.stem[6:-4]
        pocket_label = "fpocket_" + pocket_id
        mins, maxs, avg = pdb_bbox_and_avg(file, None)
        return Pocket(id=pocket_id, label=pocket_label, center=avg, min=mins, max=maxs)
    
    pdb_files = list(Path(folder_path).glob("*.pdb"))
    pockets = []
    for pdb_file in pdb_files:
        pocket = get_pocket(pdb_file)
        pockets.append(pocket)
    return pockets


def get_p2rank_pockets(predictions_file, pdb_file):
    def get_matching_column_name(df, name):
        for c in df.columns:
            if name in c:
                return c
        return None
    pockets = []
    df_pred = pd.read_csv(predictions_file)
    for idx, row in df_pred.iterrows():
        # center_x = row[get_matching_column_name(df_pred, "center_x")]
        # center_y = row[get_matching_column_name(df_pred, "center_y")]
        # center_z = row[get_matching_column_name(df_pred, "center_z")]
        # center = [center_x, center_y, center_z]
        residue_ids = row[get_matching_column_name(df_pred, "residue_ids")]
        residue_ids = [r for r in str(residue_ids).split(" ") if r]
        residue_ids = [str(r).split("_")[1] for r in residue_ids]
        pocket_id = row[get_matching_column_name(df_pred, "name")][6:].strip()
        mins, maxs, avg = pdb_bbox_and_avg(pdb_file, residue_ids)
        pocket_label = "p2rank_" + pocket_id
        pockets.append(Pocket(id=pocket_id, label=pocket_label, center=avg, min=mins, max=maxs))
    return pockets


pdb_files = list(Path(PDB_FILES_PATH).glob("*.pdb"))

for pdb_file in pdb_files:
    pdb_file_name = pdb_file.stem
    dogsite3_folder_path = "pockets/res/dogsite3/dogsite3_" + pdb_file_name + "/residues"
    fpocket_folder_path = "pockets/res/fpocket/" + pdb_file_name + "_out/pockets"
    p2rank_predictions_file = "pockets/res/p2rank/predict_" + pdb_file_name + "/" + pdb_file_name + ".pdb_predictions.csv"
    p2rank_pdb_file = "pockets/res/p2rank/predict_" + pdb_file_name + "/visualizations/data/" + pdb_file_name + ".pdb"
    
    paths_to_check = [dogsite3_folder_path, fpocket_folder_path, p2rank_predictions_file, p2rank_pdb_file]
    if not all(Path(p).exists() for p in paths_to_check):
        print(f"Skipping {pdb_file_name}: Missing required files")
        continue
    
    pockets = []
    pockets += get_dogsite3_pockets(dogsite3_folder_path)
    pockets += get_fpocket_pockets(fpocket_folder_path)
    pockets += get_p2rank_pockets(p2rank_predictions_file, p2rank_pdb_file)
    pocket_labels = [p.label for p in pockets]
    pocket_centers = [p.center for p in pockets]


    points = np.array(pocket_centers)
    clustering = DBSCAN(eps=5.0, min_samples=1).fit(points)

    cluster_labels = clustering.labels_.tolist()
    counter = Counter(cluster_labels)

    def get_most_common_keys(counter):
        max_count = max(counter.values())
        return [k for k, v in counter.items() if v == max_count]

    df = pd.DataFrame({
        "pocket_label": pocket_labels,
        "pocket_center": pocket_centers,
        "cluster_label": cluster_labels
    })

    most_common_keys = get_most_common_keys(counter)

    merged_pockets = []
    for common_key in most_common_keys:
        df_filtered = df[df["cluster_label"] == common_key]
        
        # Check if pocket_label contains at least one from each method
        labels = df_filtered["pocket_label"].tolist()
        has_dogsite3 = any(label.startswith("dogsite3_") for label in labels)
        has_fpocket = any(label.startswith("fpocket_") for label in labels)
        has_p2rank = any(label.startswith("p2rank_") for label in labels)
        
        if not (has_dogsite3 and has_fpocket and has_p2rank):
            continue
        
        pocket_labels = df_filtered["pocket_label"].tolist()
        merged_pockets.append(merge_many_pockets(
            [p for p in pockets if p.label in pocket_labels]
        ))

    with open(MERGED_POCKETS + pdb_file_name + ".json", "w") as f:
        json.dump([asdict(p) for p in merged_pockets], f,
            default=lambda o: o.tolist() if isinstance(o, np.ndarray) else o,
            indent=4,
        )

print(f"Finished merging pockets for {len(pdb_files)} PDB files.")
