#!/usr/bin/env python3
"""Extract SMILES from SDF file (DrugBank)"""

from rdkit import Chem
from rdkit.Chem import PandasTools
import pandas as pd
import os
import requests
import zipfile


def download_and_extract_sdf(url, zip_file, sdf_file):
    """Download ZIP file from a URL, extract SDF if not present."""
    # Ensure output directory exists
    out_dir = os.path.dirname(sdf_file)
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir)
    if os.path.exists(sdf_file):
        print(f"{sdf_file} already exists. Skipping download.")
        return
    if not os.path.exists(zip_file):
        print(f"Downloading ZIP file from {url}...")
        response = requests.get(url, stream=True, allow_redirects=True)
        if response.status_code == 200:
            with open(zip_file, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)
            print(f"Downloaded {zip_file}")
        else:
            raise Exception(f"Failed to download file: {response.status_code}")
    else:
        print(f"{zip_file} already exists. Skipping download.")
    # Extract SDF from ZIP
    print(f"Extracting {sdf_file} from {zip_file}...")
    with zipfile.ZipFile(zip_file, 'r') as zip_ref:
        for name in zip_ref.namelist():
            if name.endswith('.sdf'):
                zip_ref.extract(name, out_dir if out_dir else '.')
                src_path = os.path.join(out_dir if out_dir else '.', name)
                os.rename(src_path, sdf_file)
                print(f"Extracted {sdf_file}")
                break
        else:
            raise Exception("No SDF file found in the ZIP archive.")
    
def extract_smiles_from_sdf(sdf_file='structures.sdf', output_file='all_drugbank_smiles.csv'):
    """Extract SMILES from SDF file"""
    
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
        # Ensure output directory exists
        out_dir = os.path.dirname(output_file)
        if out_dir and not os.path.exists(out_dir):
            os.makedirs(out_dir)
        # Save to CSV
        df = pd.DataFrame({'SMILES': smiles_list})
        df.to_csv(output_file, index=False)
        print(f"DrugBank SMILES saved to {output_file}")
        return smiles_list
    except Exception as e:
        print(f"Error loading SDF file: {e}")
        return []

if __name__ == "__main__":
    # DrugBank Open Data SDF ZIP URL
    sdf_url = "https://go.drugbank.com/releases/5-1-14/downloads/all-open-structures"
    out_dir = os.path.dirname(os.path.abspath(__file__))
    zip_file = os.path.join(out_dir, "all-open-structures.zip")
    sdf_file = os.path.join(out_dir, "all-open-structures.sdf")
    smiles_file = os.path.join(out_dir, "all_drugbank_smiles.csv")
    try:
        download_and_extract_sdf(sdf_url, zip_file, sdf_file)
    except Exception as e:
        print(f"Download or extraction failed: {e}")
    extract_smiles_from_sdf(sdf_file, smiles_file)