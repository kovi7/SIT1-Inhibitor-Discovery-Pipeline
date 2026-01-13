
import os
import subprocess

# STEP 0 - INSTALLATION OF AUTODOCK AND DEPENDENCIES
# apt-get -qq install autodock-vina openbabel

# pip install -q rdkit meeko py3Dmol gemmi Bio pandas
# unzip ligands_pdbqt.zip -d /ligands_pdbqt


# --- STEP B: PREPARE RECEPTOR (PDB -> PDBQT) ---
PROTEIN_DIR = "../pockets/res"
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

    print(f"CONVERTING FILE: {name}")
    subprocess.run(cmd, check=True)

print("Preparation finished. Files ready: receptor.pdbqt")

LIGAND_BATCH_ROOT = "ligands_pdbqt"
RESULTS_ROOT = "docking_results"

os.makedirs(RESULTS_ROOT, exist_ok=True)
