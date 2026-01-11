
import os
import subprocess


# STEP 0 - INSTALLATION OF AUTODOCK AND DEPENDENCIES
# apt-get -qq install autodock-vina openbabel

# pip install -q rdkit meeko py3Dmol gemmi Bio pandas

# --- INPUTS ---
OUTPUT_NAME = "docking_result"
LIGANDS_CSV = "ligands.csv"
LIGAND_OUTPUT_DIR = "ligands_pdbqt"
OUTPUT_DIR = "docking_output"
CENTERS_FILE = "centers.csv"

# --- GRID BOX ---

SIZE_X = 30
SIZE_Y = 30
SIZE_Z = 30
EXHAUSTIVENESS = 8


# --- STEP B: PREPARE RECEPTOR (PDB -> PDBQT) ---
PROTEIN_DIR = "chains"
PROTEIN_PDBQT_DIR = "receptors"
os.makedirs(PROTEIN_PDBQT_DIR, exist_ok=True)

print("Preparing Receptor...")
for f in os.listdir(PROTEIN_DIR):
  if not f.lower().endswith(".pdb"):
    continue

  name = os.path.splitext(f)[0]
  input_path = os.path.join(PROTEIN_DIR, f)
  output_path = os.path.join(PROTEIN_PDBQT_DIR, f"{name}.pdbqt")

  cmd = [
        "obabel",
        "-ipdb", input_path,
        "-O", output_path,
        "-xr", "-xn", "-xp",
        "-p", "7.4"
    ]

  subprocess.run(cmd, check=True)

print("Preparation finished. Files ready: receptor.pdbqt")

LIGAND_BATCH_ROOT = "/ligands_pdbqt"
RESULTS_ROOT = "docking_results"

os.makedirs(RESULTS_ROOT, exist_ok=True)

centers = pd.read_csv(CENTERS_FILE)


# @title 5. Run Docking
# done_batches = ["batch_0000", "batch_0001","batch_0002", "batch_0003", "batch_0004", "batch_0005"]
for i, row in centers.iterrows():
    receptor_name = row["receptor"]
    pocket_name = row["pocket"]
    center_x = row["center_x"]
    center_y = row["center_y"]
    center_z = row["center_z"]

    receptor = os.path.join(PROTEIN_PDBQT_DIR, f"{receptor_name}.pdbqt")
    for batch in sorted(os.listdir(LIGAND_BATCH_ROOT)):
        # if batch <= "batch_0043":
        #     print(f"Skipping {batch}")
        #     continue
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
            ligand_file = os.path.join(batch_path, ligand)

            output_name = f"{ligand_name}__{receptor_name}__{pocket_name}.pdbqt"
            output_path = os.path.join(batch_results_dir, output_name)
            if os.path.exists(output_path):
                print(f"  Skipping {ligand_name} → {receptor_name} ({pocket_name})")
                continue
            config_content = f"""
receptor = {receptor}
ligand = {ligand_file}

center_x = {center_x}
center_y = {center_y}
center_z = {center_z}

size_x = {SIZE_X}
size_y = {SIZE_Y}
size_z = {SIZE_Z}

exhaustiveness = {EXHAUSTIVENESS}
"""

            with open("config.txt", "w") as f:
                f.write(config_content)

            print(f"Docking {ligand_name} → {receptor_name} ({pocket_name})")

            cmd = [
                "vina",
                "--config", "config.txt",
                "--out", output_path,
            ]
            subprocess.run(cmd, check=True)



