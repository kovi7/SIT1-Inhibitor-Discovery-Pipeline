import argparse
import os
import pandas as pd
import re
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D



def safe_filename(text):
    text = str(text).strip()
    text = text.replace(" ", "_")
    text = re.sub(r"[^A-Za-z0-9_.-]", "", text)
    return text


def main():
    parser = argparse.ArgumentParser(
        description="Generate one RDKit image per molecule, named by ligand + name"
    )
    parser.add_argument("--csv", required=True, help="Input CSV file")
    parser.add_argument("--outdir", default="molecule_images", help="Output directory")
    parser.add_argument("--size", type=int, nargs=2, default=[300, 300],
                        help="Image size (width height)")

    args = parser.parse_args()

    df = pd.read_csv(args.csv)

    required_cols = {"ligand", "smiles", "name"}
    if not required_cols.issubset(df.columns):
        raise ValueError(f"CSV must contain columns: {required_cols}")

    os.makedirs(args.outdir, exist_ok=True)

    for _, row in df.iterrows():
        ligand = safe_filename(row["ligand"])
        name = safe_filename(row["name"]) if pd.notna(row["name"]) and row["name"] else ""
        smiles = str(row["smiles"]).strip()

        if not smiles or smiles.lower() == "nan":
            print(f"Skipping {ligand}: empty SMILES")
            continue

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print(f"Skipping {ligand}: invalid SMILES")
            continue

        # Build filename
        if name:
            filename = f"{ligand}_{name}.png"
        else:
            filename = f"{ligand}.png"

        w, h = args.size
        drawer = rdMolDraw2D.MolDraw2DSVG(w, h)

        opts = drawer.drawOptions()
        opts.clearBackground = False
        opts.bondLineWidth = 3
        opts.fixedBondLength = 30
        opts.addStereoAnnotation = True
        opts.padding = 0.1

        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()

        svg = drawer.GetDrawingText()
        filename = filename.replace(".png", ".svg")

        with open(os.path.join(args.outdir, filename), "w") as f:
            f.write(svg)



    print(f"Images saved to: {args.outdir}")


if __name__ == "__main__":
    main()
