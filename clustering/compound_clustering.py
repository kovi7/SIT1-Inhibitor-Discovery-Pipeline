import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator, DataStructs
from rdkit.ML.Cluster import Butina
import os

def cluster_smiles(input_csv, output_csv, cutoff=0.3):
    # Load SMILES
    df = pd.read_csv(input_csv)
    smiles_list = df.iloc[:, 0].tolist()

    # Convert to molecules
    mols = [Chem.MolFromSmiles(s) for s in smiles_list]

    # Compute Morgan fingerprints
    morgan_gen = rdFingerprintGenerator.GetMorganGenerator()

    fps = [morgan_gen.GetFingerprint(mol)  for mol in mols]

    # Compute Tanimoto distance matrix (1 - similarity)
    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend([1 - x for x in sims])

    # Butina clustering
    clusters = Butina.ClusterData(dists, len(fps), cutoff, True)

    # Representatives: first SMILES in each cluster
    representatives = [smiles_list[cluster[0]] for cluster in clusters]

    print(f"Number of clusters formed: {len(clusters)}")
    print(f"Number of all compounds: {len(smiles_list)}")
    # Save representatives
    pd.DataFrame({'SMILES': representatives}).to_csv(output_csv, index=False)

if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    INPUT_CSV = os.path.join(script_dir, '..', 'lipinski_filtering', 'lipinski_filtered_smiles.csv')
    OUTPUT_CSV = os.path.join(script_dir, "cluster_representatives.csv")
    
    cluster_smiles(INPUT_CSV, OUTPUT_CSV)