import pandas as pd

def jaccard_similarity(set1, set2):
    """Calculate Jaccard similarity coefficient for two sets"""
    intersection = len(set1.intersection(set2))
    union = len(set1.union(set2))
    if union == 0:
        return 0
    return intersection / union

residue_mapping = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V"
}

df_known = pd.read_csv("known_pockets.csv")
df_known = df_known[df_known["Protein"] == "SLC6A20"]

df_new = pd.read_csv("./res/dogsitescorer/8i91/pockets.csv")  # Ligand: Proline
#df_new = pd.read_csv("./res/fpocket/8I91_out/8I91_pockets.csv")  # Ligand: Proline
#df_new = pd.read_csv("./res/fpocket/8WM3_out/8WM3_pockets.csv")  # Ligand: Tiagabine
#df_new = pd.read_csv("./res/fpocket/SIT1_Model_OO_out/SIT1_Model_OO_pockets.csv")
#df_new = pd.read_csv(r"./res/p2rank/predict_8I91/8I91.pdb_residues.csv")  # Ligand: Proline
#df_new = pd.read_csv(r"./res/p2rank/predict_8WM3/8WM3.pdb_residues.csv") # Ligand: Tiagabine

df_new.columns = df_new.columns.str.strip()
columns = df_new.columns.tolist()
print(f"Detected columns: {columns}")

if 'resname' in columns and 'resnum' in columns and 'pocket_id' in columns:
    # FPocket format
    residue_col = 'resname'
    residue_num_col = 'resnum'
    pocket_col = 'pocket_id'
    format_name = "FPocket"
elif 'residue' in columns and 'res_id' in columns and 'pocket_id' in columns:
    # DogSiteScorer format
    residue_col = 'residue'
    residue_num_col = 'res_id'
    pocket_col = 'pocket_id'
    format_name = "DogSiteScorer"
elif 'residue_name' in columns and 'residue_label' in columns and 'pocket' in columns:
    # P2Rank format
    residue_col = 'residue_name'
    residue_num_col = 'residue_label'
    pocket_col = 'pocket'
    format_name = "P2Rank"
    df_new[residue_col] = df_new[residue_col].str.strip() # clean whitespace in amino acids
else:
    # Unknown format
    print(f"Warning: Unknown format. Available columns: {columns}")
    residue_col = None
    residue_num_col = None
    pocket_col = None
    format_name = "Unknown"

print(f"Detected format: {format_name}")
if format_name != "Unknown":
    print(f"Using columns: {residue_col} + {residue_num_col}, grouped by {pocket_col}")

index = 1
scores = []
for group_value_known, group_df_known_original in df_known.groupby("Conformation"):
    group_df_known = group_df_known_original.copy()
    group_df_known["Residue"] = group_df_known["Residue"] # .str[0]  # keep only the letter
    known_residues = list(group_df_known["Residue"])
    

    if residue_col is None or residue_num_col is None or pocket_col is None:
        print(f"Error: Could not detect file format. Available columns: {columns}")
        break
        
    for pocket, group_df_new_original in df_new.groupby(pocket_col):
        if pocket == 0:  # pocket 0 seems to be for all residues that have no pocket? (?)
            continue
        group_df_new = group_df_new_original.copy()
        group_df_new["resname"] = group_df_new[residue_col].map(residue_mapping)
        group_df_new["residue"] = group_df_new["resname"].astype(str) + group_df_new[residue_num_col].astype(str)
        new_residues = list(group_df_new["residue"])

        set_k = set(known_residues)
        set_n = set(new_residues)
        jaccard = jaccard_similarity(set_k, set_n)
        scores.append(jaccard)
        if jaccard > 0.5:
        #if set_k == set_n or set_k <= set_n or set_k <= set_n:
            print(f"### RESULT {index}: ")
            print(f"Jaccard score:{jaccard}")
            print("KNOWN: ")
            known_residues.sort()
            print(known_residues)
            print(group_df_known_original.head(1))
            print("NEW: ")
            new_residues.sort()
            print(new_residues)
            print(group_df_new_original.head(1))
            print("\n\n")
            index += 1

print(f"Total pockets num: {len(scores)}")
if scores:
    print(f"Max Jaccard score: {max(scores):.4f}")
    print(f"Min Jaccard score: {min(scores):.4f}")
else:
    print("No scores calculated")
