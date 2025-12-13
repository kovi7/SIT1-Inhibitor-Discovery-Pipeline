#!/usr/bin/env python3
"""Extract SMILES from SDF file (DrugBank)"""

from rdkit import Chem
from rdkit.Chem import PandasTools
import pandas as pd

def extract_smiles_from_sdf(sdf_file='structures.sdf', output_file='all_drugbank_smiles.csv'):
    """Extract SMILES from SDF file (DrugBank)"""
    
    print(f"Loading compounds from {sdf_file}...")
    
    try:
        structures = PandasTools.LoadSDF(sdf_file)
        print(f"Loaded {len(structures)} compounds")
        
        smiles_list = []
        for romol in structures['ROMol']:
            if romol is not None:
                try:
                    smile = Chem.MolToSmiles(romol)
                    smiles_list.append(smile)
                except Exception as e:
                    print(f"Error generating SMILES: {e}")
                    continue
        
        print(f"Generated SMILES for {len(smiles_list)} compounds")
        
        # Save to CSV
        df = pd.DataFrame({'SMILES': smiles_list})
        df.to_csv(output_file, index=False)
        print(f"DrugBank SMILES saved to {output_file}")
        
        return smiles_list
        
    except Exception as e:
        print(f"Error loading SDF file: {e}")
        return []

if __name__ == "__main__":
    extract_smiles_from_sdf()