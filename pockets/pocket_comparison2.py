import pandas as pd

residue_mapping = {
    " ALA": "A",
    " ARG": "R",
    " ASN": "N",
    " ASP": "D",
    " CYS": "C",
    " GLN": "Q",
    " GLU": "E",
    " GLY": "G",
    " HIS": "H",
    " ILE": "I",
    " LEU": "L",
    " LYS": "K",
    " MET": "M",
    " PHE": "F",
    " PRO": "P",
    " SER": "S",
    " THR": "T",
    " TRP": "W",
    " TYR": "Y",
    " VAL": "V"
}

df_known = pd.read_csv("known_pockets.csv")
df_known = df_known[df_known["Protein"] == "SLC6A20"]

# df_new = pd.read_csv(r"res\p2rank\predict_8I91\8I91.pdb_residues.csv")  # Ligand: Proline
df_new = pd.read_csv(r"res\p2rank\predict_8WM3\8WM3.pdb_residues.csv")  # Ligand: Proline

index = 1
for group_value_known, group_df_known_original in df_known.groupby("Conformation"):
    group_df_known = group_df_known_original.copy()
    group_df_known["Residue"] = group_df_known["Residue"] # .str[0]  # keep only the letter
    known_residues = list(group_df_known["Residue"])
    
    for pocket, group_df_new_original in df_new.groupby(" pocket"):
        if pocket == 0:  # pocket 0 seems to be for all residues that have no pocket? (?)
            continue
        group_df_new = group_df_new_original.copy()
        group_df_new[" residue_name"] = group_df_new[" residue_name"].map(residue_mapping)
        group_df_new["residue"] = group_df_new[" residue_name"].astype(str) + group_df_new[" residue_label"].astype(str)  # new concatenated column
        new_residues = list(group_df_new["residue"])

        set_k = set(known_residues)
        set_n = set(new_residues)
        if set_k == set_n or set_k <= set_n or set_k <= set_n:
            print(f"### RESULT {index}: ")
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
