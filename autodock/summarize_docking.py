import os
import pandas as pd

DOCKING_OUTPUT_DIR = "docking_results"
rows = []

for batch in sorted(os.listdir(DOCKING_OUTPUT_DIR)):
    batch_path = os.path.join(DOCKING_OUTPUT_DIR, batch)
    if not os.path.isdir(batch_path):
        continue
    for fname in os.listdir(batch_path):
        if not fname.endswith(".pdbqt"):
            continue
        # print(fname, OUTPUT_DIR)

        filepath = os.path.join(batch_path, fname)

        with open(filepath) as f:
            for line in f:
                if line.startswith("REMARK VINA RESULT"):
                    parts = line.split()
                    score = float(parts[3])
                    break  # first pose = best score
        if score > -10:
            continue

        # parse names back out
        # OUTPUT_NAME was: ligand__receptor_i.pdbqt
        base = fname.replace(".pdbqt", "")
        print(base)
        ligand, receptor, pocket = base.split("__")[0], base.split("__")[1], base.split("__")[2]
        ligand = ligand.lower()
        rows.append({
            "ligand": ligand,
            "receptor": receptor,
            "pocket": pocket,
            "vina_score": score,
            "file": fname
        })

df = pd.DataFrame(rows)
df.to_csv("vina_scores.csv", index=False)

print("Saved vina_scores.csv")
