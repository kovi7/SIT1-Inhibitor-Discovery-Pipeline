import pandas as pd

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
df_new = pd.read_csv("8WM3_pockets.csv")


for group_value_known, group_df_known_original in df_known.groupby("Conformation"):
    group_df_known = group_df_known_original.copy()
    group_df_known = group_df_known[group_df_known["Protein"] == "SLC6A20"]
    group_df_known["Residue"] = group_df_known["Residue"].str[0]  # keep only the letter
    known_residues = list(group_df_known["Residue"])
    
    for group_value_new, group_df_new_original in df_new.groupby("pocket_id"):
        group_df_new = group_df_new_original.copy()
        group_df_new["resname"] = group_df_new["resname"].map(residue_mapping)
        new_residues = list(group_df_new["resname"])

        if set(known_residues) == set(new_residues):
            print("KNOWN: ")
            known_residues.sort()
            print(known_residues)
            print(group_df_known_original)
            print("NEW: ")
            new_residues.sort()
            print(new_residues)
            print(group_df_new_original)
            print("\n\n")
