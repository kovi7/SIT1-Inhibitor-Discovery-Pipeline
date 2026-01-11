from rdkit import Chem
from Bio.PDB import PDBParser
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.cluster import DBSCAN
from collections import Counter


def get_dogsite3_pockets(confirmation_name):
    def get_pocket(file):
        pocket_id = None
        with open(file) as f:
            for line in f:
                if line.startswith("HEADER Pocket"):
                    pocket_id = line[16:].strip()
                    pocket_id = "dogsite3_" + pocket_id
                    break

        mol = Chem.MolFromPDBFile(file, removeHs=False)
        conf = mol.GetConformer()

        coords = conf.GetPositions()      # (N, 3) Array
        center = coords.mean(axis=0)
        return (pocket_id, center.tolist())
    
    pdb_files = list(Path("res\\dogsite3\\dogsite3_" + confirmation_name + "\\residues").glob("*.pdb"))
    pockets = []
    for pdb_file in pdb_files:
        pocket = get_pocket(pdb_file)
        pockets.append(pocket)
    return pockets
    

def get_fpocket_pockets(confirmation_name):
    def get_pocket(file):
        pocket_id = file.stem[6:-4]
        pocket_id = "fpocket_" + pocket_id
        mol = Chem.MolFromPDBFile(file, removeHs=False)
        conf = mol.GetConformer()

        coords = conf.GetPositions()      # (N, 3) Array
        center = coords.mean(axis=0)
        return (pocket_id, center.tolist())
    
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
    file = "res\\p2rank\\predict_" + confirmation_name + "\\" + confirmation_name + ".pdb_predictions.csv"
    df = pd.read_csv(file)
    for idx, row in df.iterrows():
        center_x = row[get_matching_column_name(df, "center_x")]
        center_y = row[get_matching_column_name(df, "center_y")]
        center_z = row[get_matching_column_name(df, "center_z")]
        center = [center_x, center_y, center_z]
        pocket_id = row[get_matching_column_name(df, "name")][6:].strip()
        pocket_id = "p2rank_" + pocket_id
        pockets.append((pocket_id, center))
    return pockets


    
pdb_files = list(Path("res").glob("*.pdb"))

for pdb_file in pdb_files:
    name = pdb_file.stem

# pockets = []
# pockets += get_dogsite3_pockets()
# pockets += get_fpocket_pockets()
# pockets += get_p2rank_pockets()
# pocket_ids = [p[0] for p in pockets]
# pocket_centers = [p[1] for p in pockets]


# points = np.array(pocket_centers)
# clustering = DBSCAN(eps=5.0, min_samples=1).fit(points)

# labels = clustering.labels_.tolist()
# counter = Counter(labels)

# def most_common_keys(counter):
#     max_count = max(counter.values())
#     return [k for k, v in counter.items() if v == max_count]

# df = pd.DataFrame({
#     "pocket_id": pocket_ids,
#     "pocket_center": pocket_centers,
#     "label": labels
# })

# print(counter)
# most_common = most_common_keys(counter)
# print(most_common)
# df_filtered = df[df["label"].isin(most_common)]
# print(df_filtered)

# # TODO: Use the pocket with the highest score for one label
