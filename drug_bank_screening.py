#!/usr/bin/env python3

"""Script for processing and filtering chemical compounds from SDF files"""


from rdkit import Chem
from rdkit.Chem import PandasTools, Descriptors
import pandas as pd
import sys
import os

def get_all_drugs_smiles(sdf_file='structures.sdf', output_file='all_drugs_smiles.csv'):
    """Get SMILES for all compounds from Structures"""
    
    print(f"Loading compounds from {sdf_file}...")
    
    try:
        # Load Structures
        structures = PandasTools.LoadSDF(sdf_file)
        print(f"Loaded {len(structures)} compounds")
        
        # Generate SMILES from ROMol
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
        
        # Save SMILES to CSV
        df = pd.DataFrame({'SMILES': smiles_list})
        df.to_csv(output_file, index=False)
        print(f"SMILES saved to {output_file}")
        
        return smiles_list
        
    except Exception as e:
        print(f"Error loading SDF file: {e}")
        return []

def prefilter_smiles(input_file='all_drugs_smiles.csv', output_file='filtered_drugs_smiles.csv'):
    """Filter compounds based on Lipiński rule of 5"""
    
    print(f"Loading SMILES from {input_file}...")
    
    try:
        df = pd.read_csv(input_file)
        smiles_list = df['SMILES'].tolist()
    except Exception as e:
        print(f"Error loading SMILES file: {e}")
        return []
    
    filtered_smiles = []
    
    print("Filtering compounds...")
    for i, smile in enumerate(smiles_list):
        if i % 1000 == 0:  # Progress indicator
            print(f"Processed {i}/{len(smiles_list)} compounds...")
            
        if not smile or len(smile) < 5:
            continue
            
        try:
            mol = Chem.MolFromSmiles(smile) 
            if mol:
                # Basic filters
                mw = Descriptors.MolWt(mol)
                logp = Descriptors.MolLogP(mol)
                hbd = Descriptors.NumHDonors(mol)
                hba = Descriptors.NumHAcceptors(mol)
                
                # Rule of Five filters
                if (200 <= mw <= 500 and 
                    logp <= 5 and 
                    hbd <= 5 and 
                    hba <= 10): 
                    filtered_smiles.append(smile)
                    
        except Exception as e:
            print(f"Error processing SMILES {smile}: {e}")
            continue
    
    # Save filtered SMILES to CSV
    pd.DataFrame({'SMILES': filtered_smiles}).to_csv(output_file, index=False)
    print(f"Filtered compounds saved to {output_file}")
    
    return filtered_smiles

def main():
    # Step 1: Extract SMILES from SDF
    smiles_list = get_all_drugs_smiles()
    
    if not smiles_list:
        print("No compounds extracted. Exiting.")
        return
    
    # Step 2: Filter compounds
    filtered_compounds = prefilter_smiles()
    
    print(f"Final count: {len(filtered_compounds)} compounds")

if __name__ == "__main__":
    main()