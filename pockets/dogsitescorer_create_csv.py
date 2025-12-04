from Bio.PDB import PDBParser
import glob
import os

parser = PDBParser(QUIET=True)

output_folder = r"res\dogsitescorer\8i91"
folder = r"res\dogsitescorer\8i91\residues"

files = glob.glob(os.path.join(folder, "*.pdb"))

rows = []
for file in files: 
    structure = parser.get_structure("pocket", file)
    pocket_id = int(file.split("_")[-2])
    for model in structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    rows.append([
                        pocket_id,
                        atom.get_serial_number(),
                        atom.get_name(),
                        residue.get_resname(),
                        chain.get_id(),
                        residue.get_id()[1],
                        *atom.get_coord()
                    ])

import pandas as pd
df = pd.DataFrame(rows, columns=["pocket_id", "atom_id","atom","residue","chain","res_id","x","y","z"])
output_file = os.path.join(output_folder, "pockets.csv")
df.to_csv(output_file, index=False)
