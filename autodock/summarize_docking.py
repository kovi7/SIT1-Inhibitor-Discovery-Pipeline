import os
import pandas as pd

DOCKING_OUTPUT_DIR = "docking_results"
rows = []

for fname in os.listdir(DOCKING_OUTPUT_DIR):
    if not fname.endswith(".pdbqt"):
        continue
    # print(fname, OUTPUT_DIR)

    filepath = os.path.join(DOCKING_OUTPUT_DIR, fname)

    with open(filepath) as f:
        for line in f:
            if line.startswith("REMARK VINA RESULT"):
                parts = line.split()
                score = float(parts[3])
                rmsd_lb = float(parts[4])
                rmsd_ub = float(parts[5])
                break  # first pose = best score

    # parse names back out
    # OUTPUT_NAME was: ligand__receptor_i.pdbqt
    base = fname.replace(".pdbqt", "")
    print(base)
    ligand, receptor, pocket = base.split("__")[0], base.split("__")[1], base.split("__")[2]+base.split("__")[3]
    ligand = ligand.lower()
    rows.append({
        "ligand": ligand,
        "receptor": receptor,
        "pocket": pocket,
        "vina_score": score,
        "rmsd_lb": rmsd_lb,
        "rmsd_ub": rmsd_ub,
        "file": fname
    })

df = pd.DataFrame(rows)
df.to_csv("vina_scores.csv", index=False)

print("Saved vina_scores.csv")
