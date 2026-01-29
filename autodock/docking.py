
import os, json
import subprocess
import pandas as pd

# STEP 0 - INSTALLATION OF AUTODOCK AND DEPENDENCIES
# apt-get -qq install autodock-vina openbabel

# pip install -q rdkit meeko py3Dmol gemmi Bio pandas
# unzip ligands_pdbqt.zip -d /ligands_pdbqt

# --- INPUTS ---
OUTPUT_NAME = "autodock/docking_result"
CENTERS_FILE = "autodock/centers.csv"

# --- GRID BOX ---

EXHAUSTIVENESS = 8


# --- STEP B: PREPARE RECEPTOR (PDB -> PDBQT) ---
PROTEIN_DIR = "conformations/final"
PROTEIN_PDBQT_DIR = "autodock/receptors"
POCKETS_DIR = "pockets/res/_merged_pockets"

LIGAND_BATCH_ROOT = "autodock/ligands_pdbqt"
RESULTS_ROOT = "autodock/docking_results"
FILTERED_LIGANDS_CSV = "autodock/ligand_names.csv"
# centers = pd.read_csv(CENTERS_FILE)

CLUSTER_NAMES = ["v1_outward_open_cluster_001"]
filtered_ligands = pd.read_csv(FILTERED_LIGANDS_CSV)
filtered_ligand_names = set(filtered_ligands["ligand"].tolist())

for f in os.listdir(PROTEIN_DIR):
    if not f.lower().endswith(".pdb"):
        continue

    name = os.path.splitext(f)[0]
    if len(CLUSTER_NAMES) > 0 and name not in CLUSTER_NAMES:
        continue

    input_path = os.path.join(PROTEIN_DIR, f)
    output_path = os.path.join(PROTEIN_PDBQT_DIR, f"{name}.pdbqt")
    pockets_path = os.path.join(POCKETS_DIR, f"{name}.json")
    
    pockets = None
    with open(pockets_path, "r", encoding="utf-8") as f:
        pockets = json.load(f)

    for pocket in pockets:
        pocket_name = pocket["label"]
        center_x = pocket["center"][0]
        center_y = pocket["center"][1]
        center_z = pocket["center"][2]

        min_x = pocket["min"][0]
        min_y = pocket["min"][1]
        min_z = pocket["min"][2]
        max_x = pocket["max"][0]
        max_y = pocket["max"][1]
        max_z = pocket["max"][2]
        
        size_x = max_x - min_x
        size_y = max_y - min_y
        size_z = max_z - min_z

        if size_x * size_y * size_z > 27000:
            print(f"  Skipping pocket {pocket_name} as it is bigger than 27000 Å³ ({size_x * size_y * size_z} Å³)")
            continue

        receptor = os.path.join(PROTEIN_PDBQT_DIR, f"{name}.pdbqt")
        for batch in sorted(os.listdir(LIGAND_BATCH_ROOT)):
            # if batch <= "batch_0165":
            #      print(f"Skipping {batch}")
            #      continue
            batch_path = os.path.join(LIGAND_BATCH_ROOT, batch)
            if not os.path.isdir(batch_path):
                continue

            print(f"\n=== Processing {batch} ===")

            batch_results_dir = os.path.join(RESULTS_ROOT, batch)
            os.makedirs(batch_results_dir, exist_ok=True)


            for ligand in os.listdir(batch_path):
                if not ligand.endswith(".pdbqt"):
                    continue

                ligand_name = ligand.replace(".pdbqt", "")
                # UNCOMMENT FOR SPECIFICITY CHECK
                if ligand_name not in filtered_ligand_names:
                    print(f"  Skipping {ligand_name} as it is not in the filtered list")
                    continue
                ligand_file = os.path.join(batch_path, ligand)

                output_name = f"{ligand_name}__{name}__{pocket_name}.pdbqt"
                output_path = os.path.join(batch_results_dir, output_name)
                if os.path.exists(output_path):
                    print(f"  Skipping {ligand_name} → {name} ({pocket_name})")
                    continue
                config_content = f"""
receptor = {receptor}
ligand = {ligand_file}

center_x = {center_x}
center_y = {center_y}
center_z = {center_z}

size_x = {size_x}
size_y = {size_y}
size_z = {size_z}

exhaustiveness = {EXHAUSTIVENESS}
"""

                with open("config.txt", "w") as f:
                    f.write(config_content)

                print(f"Docking {ligand_name} → {name} ({pocket_name})")

                cmd = [
                    "vina",
                    "--config", "config.txt",
                    "--out", output_path,
                ]
                try:
                    subprocess.run(cmd, check=True)
                except subprocess.CalledProcessError:
                    print(f"  Ligand {ligand_name} is not valid for AutoDock Vina, skipping")
                    continue
