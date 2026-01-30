"""
Prepare receptor proteins from PDB to PDBQT format for AutoDock Vina.
Converts all PDB files from conformations/final/ to PDBQT format.
"""

import os
import subprocess

# STEP 0 - INSTALLATION OF AUTODOCK AND DEPENDENCIES
# Required system packages:  openbabel

# Input/Output paths
PROTEIN_DIR = "conformations/final"
PROTEIN_PDBQT_DIR = "autodock/receptors"

def prepare_receptors():
    """Convert PDB files to PDBQT format using OpenBabel."""
    
    os.makedirs(PROTEIN_PDBQT_DIR, exist_ok=True)
    
    print(f"Preparing receptors from {PROTEIN_DIR}...")
    
    pdb_files = [f for f in os.listdir(PROTEIN_DIR) if f.lower().endswith(".pdb")]
    
    if not pdb_files:
        print(f"ERROR: No PDB files found in {PROTEIN_DIR}")
        return
    
    print(f"Found {len(pdb_files)} PDB files to convert")
    
    successful = 0
    failed = 0
    
    for f in pdb_files:
        name = os.path.splitext(f)[0]
        input_path = os.path.join(PROTEIN_DIR, f)
        output_path = os.path.join(PROTEIN_PDBQT_DIR, f"{name}.pdbqt")
        
        # Skip if already exists
        if os.path.exists(output_path):
            print(f"  Skipping {name} (already exists)")
            successful += 1
            continue
        
        try:
            cmd = [
                "obabel",
                "-ipdb", input_path,
                "-O", output_path,
                "-xr", 
                "-xn", 
                "-xp", 
                "-p", "7.4" 
            ]
            
            print(f"  Converting {name}...")
            subprocess.run(cmd, check=True, capture_output=True)
            successful += 1
            
        except subprocess.CalledProcessError as e:
            failed += 1
            print(f"  FAILED to convert {name}: {e}")
            continue
    
    print(f"\n{'='*60}")
    print(f"Receptor preparation complete!")
    print(f"  Successful: {successful}/{len(pdb_files)}")
    print(f"  Failed: {failed}/{len(pdb_files)}")
    print(f"  Output directory: {PROTEIN_PDBQT_DIR}")
    print(f"{'='*60}")

if __name__ == "__main__":
    prepare_receptors()
