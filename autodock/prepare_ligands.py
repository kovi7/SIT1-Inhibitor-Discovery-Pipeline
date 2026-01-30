#!/usr/bin/env python3
"""
Prepare ligands from SMILES strings to PDBQT format for AutoDock Vina.
Converts filtered SMILES from Lipinski filtering into batched PDBQT files.
"""

import os
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation

# Input/Output paths
LIGANDS_CSV = "lipinski_filtering/lipinski_filtered_smiles.csv"
LIGAND_OUTPUT_DIR = "autodock/ligands_pdbqt"
BATCH_SIZE = 50  

def prepare_ligands():
    """Convert SMILES to PDBQT format in batches."""
    
    # Load filtered SMILES
    df = pd.read_csv(LIGANDS_CSV)
    N_LIGANDS = len(df)
    print(f"Loaded {N_LIGANDS} ligands from {LIGANDS_CSV}")
    
    # Add ligand names if not present
    if "Name" not in df.columns:
        df["Name"] = [f"ligand_{i}" for i in range(len(df))]
    
    # Sort by ligand name lexicographically to ensure consistent batching
    df = df.sort_values("Name").reset_index(drop=True)
    print(f"Sorted {N_LIGANDS} ligands lexicographically by name")

    # Create base output directory
    os.makedirs(LIGAND_OUTPUT_DIR, exist_ok=True)
    
    successful = 0
    failed = 0
    #iterate lexicographically by Name
    for idx, row in df.iterrows():
        smiles = row["SMILES"]
        ligand_name = row["Name"]
        
        # Determine batch directory based on sorted position
        batch_num = idx // BATCH_SIZE
        batch_dir = os.path.join(LIGAND_OUTPUT_DIR, f"batch_{batch_num:04d}")
        os.makedirs(batch_dir, exist_ok=True)
        
        output_path = os.path.join(batch_dir, f"{ligand_name}.pdbqt")
        
        # Skip if already exists
        if os.path.exists(output_path):
            print(f" Skipping {ligand_name} (already exists)")
            successful += 1
            continue
        
        try:
            # Create RDKit molecule from SMILES
            mol = Chem.MolFromSmiles(smiles)
            mol = Chem.AddHs(mol)
            result = AllChem.EmbedMolecule(mol)
            AllChem.MMFFOptimizeMolecule(mol)
            
            # Convert to PDBQT using Meeko
            prep = MoleculePreparation()
            prep.prepare(mol)
            
            pdbqt_string = prep.write_pdbqt_string()
            
            # Save to file
            with open(output_path, "w") as f:
                f.write(pdbqt_string)
            
            successful += 1
            print(f"    Prepared {ligand_name}")
                
        except Exception as e:
            failed += 1
            print(f"    FAILED {ligand_name}: {str(e)}")
            continue
    
    print(f"\n{'='*60}")
    print(f"Ligand preparation complete")
    print(f"  Successful: {successful}/{N_LIGANDS}")
    print(f"  Failed: {failed}/{N_LIGANDS}")
    print(f"  Output directory: {LIGAND_OUTPUT_DIR}")
    print(f"{'='*60}")

if __name__ == "__main__":
    prepare_ligands()
