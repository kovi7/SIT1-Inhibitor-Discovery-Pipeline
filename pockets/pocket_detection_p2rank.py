import glob
import subprocess
import os

P2RANK = os.path.expanduser("~/p2rank-2.5.1/distro/prank")
CONFIRMATIONS_FOLDER = "CONFIRMATIONS_FOLDER"

for pdb in glob.glob(os.path.join(CONFIRMATIONS_FOLDER, "*.pdb")):
    subprocess.run([P2RANK, "predict", "-f", pdb], check=True)
    