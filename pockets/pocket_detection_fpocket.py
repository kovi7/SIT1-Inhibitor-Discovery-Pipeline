# pip install biopython pandas7
# sudo apt install fpocket


import os
import subprocess
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser, PDBIO

##########################
# 1) Convert CIF --> PDB
##########################

def cif_to_pdb(cif_path, pdb_path):
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("model", cif_path)
    io = PDBIO()
    io.set_structure(structure)
    io.save(pdb_path)
    print(f"[OK] Converted CIF → PDB: {pdb_path}")


#################
# 2) Run fpocket
#################

def run_fpocket(pdb_path):
    print(f"[RUN] fpocket on {pdb_path}")
    subprocess.run(["fpocket", "-f", pdb_path], check=True)
    out_dir = pdb_path.replace(".pdb", "") + "_out"  # 8WM3.pdb --> folder 8WM3_out
    pockets_dir = os.path.join(out_dir, "pockets")
    if not os.path.isdir(pockets_dir):
        raise RuntimeError("fpocket output not found!")
    return out_dir, pockets_dir


##########################
# 3) Extract Pocket-Residues
##########################

def extract_residues(pocket_pdb):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("pocket", pocket_pdb)
    residues = set()
    for atom in structure.get_atoms():
        res = atom.get_parent()
        residues.add((
            res.get_resname(),
            res.get_id()[1],
            res.get_full_id()[2]  # chain
        ))
    return sorted(residues)


##########################
# 4) Pipeline für ein PDB/CIF
##########################

def process_structure(path):
    base = os.path.splitext(os.path.basename(path))[0]
    # Falls CIF --> in PDB konvertieren
    if path.endswith(".cif") or path.endswith(".mmcif"):
        pdb_path = base + ".pdb"
        cif_to_pdb(path, pdb_path)
    else:
        pdb_path = path

    # fpocket ausführen
    out_dir, pockets_dir = run_fpocket(pdb_path)

    # CSV vorbereiten
    rows = []
    for filename in os.listdir(pockets_dir):
        if filename.endswith("_atm.pdb"):
            pocket_id = filename.split("_")[0].replace("pocket", "")
            pocket_file = os.path.join(pockets_dir, filename)

            residues = extract_residues(pocket_file)
            for resname, resnum, chain in residues:
                rows.append([base, pocket_id, resname, resnum, chain])

    df = pd.DataFrame(rows, columns=["structure", "pocket_id", "resname", "resnum", "chain"])
    csv_path = os.path.join(out_dir, f"{base}_pockets.csv")
    df.to_csv(csv_path, index=False)

    print(f"[OK] Saved pocket CSV: {csv_path}")


##########################
# 5) Main: Ordner voller PDB/CIFs verarbeiten
##########################


RESOURCE_DIR = "res"

if __name__ == "__main__":
    import glob

    # alle .pdb und .cif im Ordner finden
    files = glob.glob(os.path.join(RESOURCE_DIR, "*.pdb")) \
        + glob.glob(os.path.join(RESOURCE_DIR, "*.cif")) \
        + glob.glob(os.path.join(RESOURCE_DIR, "*.mmcif"))

    if not files:
        print("Keine .pdb/.cif Dateien gefunden!")
        exit()

    print(f"[INFO] Found {len(files)} structure files:")
    for f in files:
        print("   →", f)

    for f in files:
        process_structure(f)

    print("\n[FINISHED] All structures processed.")
