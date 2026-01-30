"""
Run AutoDock Vina docking for all ligands against all receptor pockets.
Processes ligand batches against conformations with merged pocket information.
"""

import os
import json
import subprocess
import pandas as pd

# Make sure the required tools are installed
# apt-get -qq install autodock-vina 

# --- INPUTS ---
PROTEIN_DIR = "conformations/final"
PROTEIN_PDBQT_DIR = "autodock/receptors"
POCKETS_DIR = "pockets/res/_merged_pockets"
LIGAND_BATCH_ROOT = "autodock/ligands_pdbqt"
RESULTS_ROOT = "autodock/docking_results"
FILTERED_LIGANDS_CSV = "autodock/ligand_names.csv"

# --- GRID BOX ---
EXHAUSTIVENESS = 8
MAX_POCKET_VOLUME = 27000  # 30A ^ 3 - skip pockets larger than this

# --- CONFIGURATION ---
# Set to empty list to process all clusters
# Set to specific names to process only those: ["v1_outward_open_cluster_001"]
CLUSTER_NAMES = []

# Set to True to only dock ligands listed in FILTERED_LIGANDS_CSV
USE_FILTERED_LIGANDS = False


def run_docking():
    """Execute docking for all receptor-ligand combinations."""
    
    # Load filtered ligands if specified
    filtered_ligand_names = set()
    if USE_FILTERED_LIGANDS and os.path.exists(FILTERED_LIGANDS_CSV):
        filtered_ligands = pd.read_csv(FILTERED_LIGANDS_CSV)
        filtered_ligand_names = set(filtered_ligands["ligand"].tolist())
        print(f"Using filtered ligands: {len(filtered_ligand_names)} ligands")
    
    # Get all PDB files in the protein directory
    pdb_files = [f for f in os.listdir(PROTEIN_DIR) if f.lower().endswith(".pdb")]
    
    if not pdb_files:
        print(f"ERROR: No PDB files found in {PROTEIN_DIR}")
        return
    
    print(f"Found {len(pdb_files)} receptor conformations")
    
    # Process each receptor
    for pdb_file in pdb_files:
        name = os.path.splitext(pdb_file)[0]
        
        # Skip if filtering by cluster names and this isn't in the list
        if len(CLUSTER_NAMES) > 0 and name not in CLUSTER_NAMES:
            print(f"\nSkipping {name} (not in CLUSTER_NAMES filter)")
            continue
        
        receptor_pdbqt = os.path.join(PROTEIN_PDBQT_DIR, f"{name}.pdbqt")
        pockets_path = os.path.join(POCKETS_DIR, f"{name}.json")
        
        # Check if receptor PDBQT exists
        if not os.path.exists(receptor_pdbqt):
            print(f"\nERROR: Receptor PDBQT not found: {receptor_pdbqt}")
            print(f"  Run file_conversion.py first to prepare receptors")
            continue
        
        # Check if pockets file exists
        if not os.path.exists(pockets_path):
            print(f"\nWARNING: Pockets file not found: {pockets_path}")
            print(f"  Skipping {name}")
            continue
        
        # Load pockets
        with open(pockets_path, "r", encoding="utf-8") as f:
            pockets = json.load(f)
        
        print(f"\n{'='*60}")
        print(f"Processing receptor: {name}")
        print(f"  Pockets: {len(pockets)}")
        print(f"{'='*60}")
        
        # Process each pocket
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
            
            volume = size_x * size_y * size_z
            
            # Skip pockets that are too large
            if volume > MAX_POCKET_VOLUME:
                print(f"\n  Skipping pocket {pocket_name} (volume {volume:.0f} Ų > {MAX_POCKET_VOLUME} ų)")
                continue
            
            print(f"\n  Processing pocket: {pocket_name} (volume: {volume:.0f} ų)")
            
            # Process all ligand batches
            process_ligand_batches(
                receptor_pdbqt, name, pocket_name,
                center_x, center_y, center_z,
                size_x, size_y, size_z,
                filtered_ligand_names
            )


def process_ligand_batches(receptor, receptor_name, pocket_name,
                          center_x, center_y, center_z,
                          size_x, size_y, size_z,
                          filtered_ligand_names):
    """Process all ligand batches for a given receptor-pocket combination."""
    
    if not os.path.exists(LIGAND_BATCH_ROOT):
        print(f"    ERROR: Ligand directory not found: {LIGAND_BATCH_ROOT}")
        print(f"    Run prepare_ligands.py first")
        return
    
    batch_dirs = sorted([d for d in os.listdir(LIGAND_BATCH_ROOT) 
                        if os.path.isdir(os.path.join(LIGAND_BATCH_ROOT, d)) 
                        and d.startswith("batch_")])
    
    total_docked = 0
    total_skipped = 0
    total_failed = 0
    
    for batch in batch_dirs:
        batch_path = os.path.join(LIGAND_BATCH_ROOT, batch)
        batch_results_dir = os.path.join(RESULTS_ROOT, batch)
        os.makedirs(batch_results_dir, exist_ok=True)
        
        # Get all ligands in this batch
        ligands = [f for f in os.listdir(batch_path) if f.endswith(".pdbqt")]
        
        for ligand_file in ligands:
            ligand_name = ligand_file.replace(".pdbqt", "")
            
            # Skip if using filtered list and ligand not in it
            if USE_FILTERED_LIGANDS and ligand_name not in filtered_ligand_names:
                total_skipped += 1
                continue
            
            ligand_path = os.path.join(batch_path, ligand_file)
            output_name = f"{ligand_name}__{receptor_name}__{pocket_name}.pdbqt"
            output_path = os.path.join(batch_results_dir, output_name)
            
            # Skip if already docked
            if os.path.exists(output_path):
                total_skipped += 1
                print(f"    Skipping {ligand_name} (already docked)")
                continue
            
            # Run docking
            success = dock_ligand(
                receptor, ligand_path, output_path,
                center_x, center_y, center_z,
                size_x, size_y, size_z,
                ligand_name, receptor_name, pocket_name
            )
            
            if success:
                total_docked += 1
            else:
                total_failed += 1
    
    print(f"    Docked: {total_docked}, Skipped: {total_skipped}, Failed: {total_failed}")


def dock_ligand(receptor, ligand, output,
               center_x, center_y, center_z,
               size_x, size_y, size_z,
               ligand_name, receptor_name, pocket_name):
    """Dock a single ligand to a receptor pocket."""
    
    # Create config file content
    config_content = f"""receptor = {receptor}
ligand = {ligand}

center_x = {center_x}
center_y = {center_y}
center_z = {center_z}

size_x = {size_x}
size_y = {size_y}
size_z = {size_z}

exhaustiveness = {EXHAUSTIVENESS}
"""
    
    # Write temporary config file
    config_file = "autodock/config_temp.txt"
    with open(config_file, "w") as f:
        f.write(config_content)
    
    # Run AutoDock Vina
    cmd = [
        "vina",
        "--config", config_file,
        "--out", output,
    ]
    
    try:
        subprocess.run(cmd, check=True, text=True)
        return True
    except subprocess.CalledProcessError as e:
        return False


if __name__ == "__main__":
    print("="*60)
    print("AutoDock Vina Docking Pipeline")
    print("="*60)
    run_docking()
    print("\n" + "="*60)
    print("Docking complete!")
    print("="*60)
