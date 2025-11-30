from bioemu.sample import main as bioemu_sample
import argparse
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(
        description="Run BioEmu on a FASTA file and standardize outputs "
                    "to: sequence.fasta, topology.pdb, samples.xtc"
    )
    parser.add_argument(
        "fasta",
        help="Path to input FASTA file (single-sequence)."
    )
    parser.add_argument(
        "--num-samples",
        type=int,
        default=1000,
        help="Number of samples to generate (default: 1000)."
    )
    args = parser.parse_args()
    fasta_path = Path(args.fasta).expanduser().resolve()
    if not fasta_path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    # Output directory: same folder, named after FASTA basename (without extension)
    parent_dir = fasta_path.parent
    protein_name = fasta_path.stem  # e.g. Q695T7 from Q695T7.fasta
    out_dir = parent_dir / protein_name
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Input FASTA : {fasta_path}")
    print(f"Protein name: {protein_name}")
    print(f"Output dir  : {out_dir}")
    print(f"num_samples : {args.num_samples}")

    # ---- Run BioEmu sampling via Python API ----
    # According to the README, `sequence` can be either an amino-acid string or a path to a single-sequence FASTA file
    # This call will populate `out_dir` with BioEmu outputs.
    print("Running BioEmu sampling...")
    bioemu_sample(
        sequence=str(fasta_path),          # path to FASTA in our output dir
        num_samples=args.num_samples,   # how many samples to draw
        output_dir=str(out_dir),        # where to write BioEmu outputs
    )
    print("\nDone.")
    print("Key files in the output folder:")
    print(f"  - {out_dir / 'sequence.fasta'}")
    print(f"  - {out_dir / 'topology.pdb'}")
    print(f"  - {out_dir / 'samples.xtc'}")


if __name__ == "__main__":
    main()