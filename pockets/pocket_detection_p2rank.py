import glob
import subprocess
import os

P2RANK_FOLDER = os.path.expanduser("~/p2rank-2.5.1/distro")
CONFIRMATIONS_FOLDER = "/mnt/c/Users/tobi8/Documents/GitHub/InterdisciplinaryTeamProject/Warsaw_Team_5/pockets/res"
BASE_OUTPUT_FOLDER = "/mnt/c/Users/tobi8/Documents/GitHub/InterdisciplinaryTeamProject/Warsaw_Team_5/pockets/p2rank_output"

if not os.path.exists(P2RANK_FOLDER):
    print(f"Folder not found: {P2RANK_FOLDER}")
if not os.path.exists(CONFIRMATIONS_FOLDER):
    print(f"Folder not found: {CONFIRMATIONS_FOLDER}")
if not os.path.isfile(os.path.join(P2RANK_FOLDER, "prank")):
    print(f"prank not found in: {P2RANK_FOLDER}")

for pdb in glob.glob(os.path.join(CONFIRMATIONS_FOLDER, "*.pdb")):
    pdb_name = os.path.splitext(os.path.basename(pdb))[0]
    pdb_output_folder = os.path.join(BASE_OUTPUT_FOLDER, f"predict_{pdb_name}")
    os.makedirs(pdb_output_folder, exist_ok=True)
    subprocess.run([P2RANK_FOLDER, "predict", "-f", pdb, "-o", pdb_output_folder], check=True)
