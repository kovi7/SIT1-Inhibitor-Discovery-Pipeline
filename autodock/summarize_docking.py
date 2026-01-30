import os
import pandas as pd

SPECIFICITY = True

DOCKING_OUTPUT_DIR = "docking_results"

SLC19__PROTEIN_NAME = "8wby"
SCORES_FILE = SLC19__PROTEIN_NAME + "_vina_scores.csv" if SPECIFICITY else "vina_scores.csv"

rows = []

for batch in sorted(os.listdir(DOCKING_OUTPUT_DIR)):
    batch_path = os.path.join(DOCKING_OUTPUT_DIR, batch)
    if not os.path.isdir(batch_path):
        continue
    for fname in os.listdir(batch_path):
        if not fname.endswith(".pdbqt"):
            continue
        
        filepath = os.path.join(batch_path, fname)

        base = fname.replace(".pdbqt", "")
        print(base)
        ligand, receptor, pocket = base.split("__")[0], base.split("__")[1], base.split("__")[2]
        if SPECIFICITY and not receptor == SLC19__PROTEIN_NAME:
            continue
        ligand = ligand.lower()

        with open(filepath) as f:
            for line in f:
                if line.startswith("REMARK VINA RESULT"):
                    parts = line.split()
                    score = float(parts[3])
                    break  

        rows.append({
            "ligand": ligand,
            "receptor": receptor,
            "pocket": pocket,
            "vina_score": score,
            "file": fname
        })

df = pd.DataFrame(rows)
df.to_csv(SCORES_FILE, index=False)

print(f"Saved {SCORES_FILE}, number of rows: {len(df)}")