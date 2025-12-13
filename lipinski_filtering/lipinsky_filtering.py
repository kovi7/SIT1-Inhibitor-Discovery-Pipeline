from rdkit import Chem
from rdkit.Chem import PandasTools, Descriptors
import pandas as pd


def prefilter_smiles(input_file='all_drugbank_smiles.csv', output_file='lipinski_filtered_smiles.csv'):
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
                rot_bonds = Descriptors.NumRotatableBonds(mol)
                psa = Descriptors.TPSA(mol)
                
                # Rule of Five filters
                if (75 <= mw <= 600 and  
                    -3 <= logp <= 6 and 
                    hbd <= 6 and  
                    hba <= 12 and
                    rot_bonds <= 10 and
                    20 <= psa <= 200): 
                    filtered_smiles.append(smile)
                    
        except Exception as e:
            print(f"Error processing SMILES {smile}: {e}")
            continue
    
    # Save filtered SMILES to CSV
    pd.DataFrame({'SMILES': filtered_smiles}).to_csv(output_file, index=False)
    print(f"Filtered compounds saved to {output_file}")
    
    return filtered_smiles

def main():
    
    # Step 2: Filter compounds
    filtered_compounds = prefilter_smiles()
    
    print(f"Final count: {len(filtered_compounds)} compounds")

if __name__ == "__main__":
    main()