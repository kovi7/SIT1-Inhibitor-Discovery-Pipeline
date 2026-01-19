import pandas as pd

INPUT_CSV = "vina_scores.csv"
OUTPUT_CSV = "vina_scores_leq_-10.csv"
LIGAND_NAMES_FILE = "ligand_names.csv"

df = pd.read_csv(INPUT_CSV)

filtered = df[df["vina_score"] <= -10]
ligand_names_df = pd.DataFrame({"ligand": filtered["ligand"].unique()})
filtered.to_csv(OUTPUT_CSV, index=False)

print(f"Saved {OUTPUT_CSV} ({len(filtered)} rows)")

ligand_names_df.to_csv(LIGAND_NAMES_FILE, index=False)
print(f"Saved {LIGAND_NAMES_FILE} ({len(ligand_names_df)} rows)")