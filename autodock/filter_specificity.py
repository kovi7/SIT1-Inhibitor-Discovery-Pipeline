import pandas as pd
import glob
import os

INPUT_CSV_8wby = "8wby_vina_scores.csv"
INPUT_CSV_OTHER = "vina_scores_leq_-10.csv"
OUTPUT_CSV = "all_vina_scores.csv"
FILTERED_CSV = "filtered_specificity_vina_scores.csv"
LIGAND_DIR = "ligands_pdbqt"
COL_TO_CLEAR = "8WM3_one_chain_dogsite3_11+dogsite3_6+fpocket_5+p2rank_2"

df1 = pd.read_csv(INPUT_CSV_8wby)
df1 = df1[["ligand", "pocket", "vina_score"]]

df1 = df1.pivot_table(
    index="ligand",
    columns="pocket",
    values="vina_score",
    aggfunc="first"
).reset_index()

df1 = df1.rename(columns={
    "occluded": "8wby_occluded",
    "outward-open": "8wby_outward_open"
})


df2 = pd.read_csv(INPUT_CSV_OTHER)
df2["receptor_pocket"] = df2["receptor"] + "_" + df2["pocket"]

df2 = df2.pivot_table(
    index="ligand",
    columns="receptor_pocket",
    values="vina_score",
    aggfunc="first"
).reset_index()

merged = df1.merge(df2, on="ligand", how="inner")

needed_ligands = set(merged["ligand"])
smiles_map = {}

for batch_dir in glob.glob(f"{LIGAND_DIR}/batch_*"):
    for path in glob.glob(os.path.join(batch_dir, "ligand_*.pdbqt")):
        ligand = os.path.basename(path).replace(".pdbqt", "")

        if ligand not in needed_ligands:
            continue

        if ligand in smiles_map:
            continue

        with open(path) as f:
            first_line = f.readline().strip()
            if first_line.startswith("REMARK SMILES"):
                smiles_map[ligand] = first_line.replace("REMARK SMILES", "").strip()

merged.insert(1, "SMILES", merged["ligand"].map(smiles_map))

merged.to_csv(OUTPUT_CSV, index=False)
print(f"Saved {OUTPUT_CSV} ({len(merged)} rows)")

merged_filtered = merged[
    (merged["8wby_occluded"] > -5) &
    (merged["8wby_outward_open"] > -5)
]

merged_filtered[COL_TO_CLEAR] = ""
    
merged_filtered.to_csv(FILTERED_CSV, index=False)
print(f"Saved {FILTERED_CSV} ({len(merged_filtered)} rows)")
