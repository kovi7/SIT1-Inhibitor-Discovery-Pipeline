#!/usr/bin/env python3
"""Filter compounds using Lipinski rule of 5"""

from rdkit import Chem
from rdkit.Chem import PandasTools, Descriptors
import pandas as pd
import os


def prefilter_smiles(input_file=None, output_file='lipinski_filtered_smiles.csv'):
    """Filter compounds based on Lipiński rule of 5"""
    # Resolve default input path relative to this script folder
    if input_file is None:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        input_file = os.path.join(script_dir, '..', 'all_drugbank_compounds', 'all_drugbank_smiles.csv')

    print(f"Loading SMILES from {input_file}...")
    
    try:
        if not os.path.exists(input_file):
            raise FileNotFoundError(f"File not found at {input_file}. If running from {os.getcwd()}, try setting input_file to '../all_drugbank_compounds/all_drugbank_smiles.csv' or an absolute path.")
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
                violations = 0

                if mw > 500: violations += 1
                if logp > 5: violations += 1
                if hbd > 5: violations += 1
                if hba > 10: violations += 1

                if violations <= 1:
                    filtered_smiles.append(smile)
                    
        except Exception as e:
            print(f"Error processing SMILES {smile}: {e}")
            continue
    
    # Ensure output directory exists
    out_dir = os.path.dirname(output_file)
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir)
    # Save filtered SMILES to CSV
    pd.DataFrame({'SMILES': filtered_smiles}).to_csv(output_file, index=False)
    print(f"Filtered compounds saved to {output_file}")
    return filtered_smiles

def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    input_file = os.path.join(script_dir, '..', 'all_drugbank_compounds', 'all_drugbank_smiles.csv')
    output_file = os.path.join(script_dir, 'lipinski_filtered_smiles.csv')
    filtered_compounds = prefilter_smiles(input_file=input_file, output_file=output_file)
    print(f"Final count: {len(filtered_compounds)} compounds")

if __name__ == "__main__":
    main()