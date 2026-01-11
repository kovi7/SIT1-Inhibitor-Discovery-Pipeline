from rdkit import Chem
from Bio.PDB import PDBParser
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.cluster import DBSCAN
from collections import Counter
from dataclasses import dataclass, asdict
import json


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
    residue_ids : iterable of str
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
    residue_ids = set(residue_ids)
    coords = []

    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                res_id = line[23:26].strip()
                if res_id in residue_ids:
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


def get_dogsite3_pockets(confirmation_name):
    def get_pocket(file):
        pocket_id = None
        with open(file) as f:
            for line in f:
                if line.startswith("HEADER Pocket"):
                    pocket_id = line[16:].strip()
                    pocket_label = "dogsite3_" + pocket_id
                    break

        mol = Chem.MolFromPDBFile(file, removeHs=False)
        conf = mol.GetConformer()

        coords = conf.GetPositions()      # (N, 3) Array
        center = coords.mean(axis=0)
        bbox_mins = coords.min(axis=0)
        bbox_maxs = coords.max(axis=0)
        return Pocket(id=pocket_id, label=pocket_label, center=center, min=bbox_mins, max=bbox_maxs)
    
    pdb_files = list(Path("res\\dogsite3\\dogsite3_" + confirmation_name + "\\residues").glob("*.pdb"))
    pockets = []
    for pdb_file in pdb_files:
        pocket = get_pocket(pdb_file)
        pockets.append(pocket)
    return pockets
    

def get_fpocket_pockets(confirmation_name):
    def get_pocket(file):
        pocket_id = file.stem[6:-4]
        pocket_label = "fpocket_" + pocket_id
        mol = Chem.MolFromPDBFile(file, removeHs=False)
        conf = mol.GetConformer()

        coords = conf.GetPositions()      # (N, 3) Array
        center = coords.mean(axis=0)
        bbox_mins = coords.min(axis=0)
        bbox_maxs = coords.max(axis=0)
        return Pocket(id=pocket_id, label=pocket_label, center=center, min=bbox_mins, max=bbox_maxs)
    
    pdb_files = list(Path("res\\fpocket\\" + confirmation_name + "_out\\pockets").glob("*.pdb"))
    pockets = []
    for pdb_file in pdb_files:
        pocket = get_pocket(pdb_file)
        pockets.append(pocket)
    return pockets


def get_p2rank_pockets(confirmation_name):
    def get_matching_column_name(df, name):
        for c in df.columns:
            if name in c:
                return c
        return None
    pockets = []
    predictions_file = "res\\p2rank\\predict_" + confirmation_name + "\\" + confirmation_name + ".pdb_predictions.csv"
    residues_file = "res\\p2rank\\predict_" + confirmation_name + "\\" + confirmation_name + ".pdb_residues.csv"
    pdb_file = "res\\p2rank\\predict_" + confirmation_name + "\\visualizations\\data\\" + confirmation_name + ".pdb"
    df_pred = pd.read_csv(predictions_file)
    # df_residues = pd.read_csv(residues_file, skipinitialspace=True)
    # df_residues.columns = df_residues.columns.str.strip()
    # df_residues = df_residues.applymap(lambda x: x.strip() if isinstance(x, str) else x)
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


    
pdb_files = list(Path("res").glob("*.pdb"))

for pdb_file in pdb_files:
    pdb_file_name = pdb_file.stem

    pockets = []
    pockets += get_dogsite3_pockets(pdb_file_name)
    pockets += get_fpocket_pockets(pdb_file_name)
    pockets += get_p2rank_pockets(pdb_file_name)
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
    # df_filtered = df[df["label"].isin(most_common_keys)]
    # print(df_filtered)

    merged_pockets = []
    for common_key in most_common_keys:
        df_filtered = df[df["cluster_label"] == common_key]
        pocket_labels = df_filtered["pocket_label"].tolist()
        merged_pockets.append(merge_many_pockets(
            [p for p in pockets if p.label in pocket_labels]
        ))

    with open("res\\" + pdb_file_name + ".json", "w") as f:
        json.dump([asdict(p) for p in merged_pockets], f,
            default=lambda o: o.tolist() if isinstance(o, np.ndarray) else o,
            indent=4,
        )
