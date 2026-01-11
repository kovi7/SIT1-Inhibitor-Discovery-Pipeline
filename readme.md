# SLC6A20 (SIT1) inhibitor identification project

Automated, reproducible workflow to prioritize putative small-molecule inhibitors of the human SLC6A20 transporter (SIT1), with explicit handling of conformational diversity (reference structures plus BioEmu ensembles for isoforms V1 and V2) and selectivity checks against the close homolog SLC6A19 (B0AT1).

## Overview
This repository implements an end-to-end computational pipeline that combines
- compound library curation (DrugBank), filtering, and chemical diversity reduction,
- receptor ensemble generation and selection (BioEmu + RMSD clustering),
- binding pocket detection and comparison (orthosteric and putative allosteric sites),
- virtual screening (docking) and post-processing,
to output a ranked shortlist of candidates with supporting evidence and reproducible logs.

Course: **MEET-EU 2025-26**

## Authors
- Tobias Zillmann ([@tobitoast4](https://github.com/tobitoast4))
- Julia Świątkowska ([@julx666](https://github.com/julx666))
- Julia Karmowska ([@jkarmowska](https://github.com/jkarmowska))
- Justyna Kowalska ([@kovi7](https://github.com/kovi7))
- Zofia Hendrysiak ([@hendrysiakz](https://github.com/hendrysiakz))

## Project goal
Identify a shortlist candidate inhibitors predicted to bind SLC6A20 with plausible interactions and improved selectivity versus close homologs, especially SLC6A19 (B0AT1) and Provide a fully automated, reproducible pipeline that runs end-to-end on example inputs without manual intervention, producing final ranked compounds and the supporting evidence.

## Biological context
SLC6A20 (SIT1) is an amino acid transporter from the SLC6 family, implicated in glycine and proline transport. The SLC6 family follows a gated-pore transport cycle with distinct conformations (outward-open, occluded, inward-open). Conformation choice can change pocket accessibility and therefore screening outcomes.

## Target structures and conformations
We consider 3 reference states:
- Occluded, substrate-bound, PDB 8I91 (Proline)
- Inward-open, inhibitor-bound, PDB 8WM3 (Tiagabine)
- Outward-open, homology model, SIT1_Model_OO (based on SLC6A19)

### Isoforms and conformational sampling
We generate conformational ensembles from sequence using BioEmu for:
- **SLC6A20 V1**
- **SLC6A20 V2**
- **SLC6A19**, used as a selectivity control

Ensembles are clustered (RMSD-based, GROMACS) and cluster representatives are used to build a compact receptor panel for pocket detection and docking.

# <TODO>


## Pipeline workflow 
1) **Compound preparation**
   - retrieve DrugBank set
   - standardize and filter (Lipinski)
   - chemical clustering for diversity reduction (RDKit fingerprints, Tanimoto, Butina)
2) **Receptor preparation**
   - prepare reference structures (8I91, 8WM3, SIT1_Model_OO)
   - generate BioEmu ensembles for SLC6A20 V1, SLC6A20 V2, SLC6A19
   - RMSD clustering and selection of representatives
3) **Pocket definition**
   - orthosteric pocket definition from ligand-centric residues (Proline, Tiagabine)
   - candidate allosteric pockets from outward-open receptors and pocket tools
   - cross-tool and cross-conformation pocket comparison
4) **Virtual screening**
   - docking against SLC6A20 receptors (orthosteric and or allosteric grids)
   - docking against SLC6A19 receptors for selectivity control
5) **Post-processing and ranking**
   - aggregate docking scores across receptor panel
   - selectivity penalty based on SLC6A19 docking
   - final ranked shortlist, export tables and report-ready summaries
  
Schema:
Input -> Prepare compounds -> Prepare receptors -> Define pockets -> Dock -> Aggregate and rank -> Results

## Installation
Requirements (edit to match your stack):
- Python >= 3.10
- One environment manager: uv or conda
- Docking backend: AutoDock Vina or Glide or other (state which one)
- Optional: PyMOL for structure inspection and pocket validation

Recommended:
- Linux or WSL2

### Option A: uv
1) Install uv
2) Create venv
3) Install package

### Option B: conda
1) conda env create -f environment.yml
2) conda activate <env>

## Quickstart
Minimal end-to-end run on example data:

1) Setup environment
2) Download or place required structures into data/structures/
3) Run the pipeline
   - snakemake --cores 4
   - or python -m <package> run --config config/config.yaml
4) Inspect outputs in results/

## Configuration
All parameters are controlled via:
- config/config.yaml

Key config blocks (examples):
- target structures and ligands
- pocket definition mode (residue list, distance cutoff, cavity detection)
- homolog set specification (FASTA list, Uniprot IDs, or local structures)
- docking settings (grid, exhaustiveness, number of poses)
- scoring weights (interaction vs specificity)

## Inputs and outputs

### Inputs
- Target structure(s): PDB for 8I91 and or 8WM3, outward-open model if used
- Homolog set: sequences and or structures of SLC6 family members
- Compound library: SDF or SMILES, plus optional known ligands for benchmarking

### Outputs
- results/pockets/
  - pocket_residues.csv
  - pocket_visualization.pse (optional)
- results/specificity/
  - residue_specificity_scores.csv
  - alignment_summary.tsv
- results/screening/
  - docking_poses/
  - docking_scores.csv
  - ranked_candidates.csv
- results/final/
  - top10_candidates.md
  - summary_figures/ (optional)
 
---

## Dataset and library curation

### Compound source
- **DrugBank** (approved, investigational, experimental)

### Filtering
- Lipinski Rule of Five filter (configurable)

### Diversity reduction
- RDKit fingerprints + Tanimoto similarity
- Butina clustering (similarity threshold configurable, commonly 0.70)
- representative selection per cluster (centroid or best-scoring later in screening)

Outputs:
- filtered compound set
- cluster assignments and chosen representatives

---

## Pocket detection and comparison
We use multiple pocket detection tools, because each tool has biases and no single method consistently recovers all relevant cavities across conformations.

Tools (depending on availability in your environment):
- fpocket
- p2rank
- DoGSiteScorer or DoGSite3
- PocketMiner

Pocket comparison (recommended):
- residue-set overlap (Jaccard index) for pocket identity across conformations
- pocket center distance (for example < 5 Å) as a geometric sanity check

---

## Virtual screening and selectivity logic

Docking backend (choose what you actually run and keep it consistent):
- AutoDock Vina or AutoDock4

Screening logic (typical):
1) dock one representative ligand per chemical cluster against selected SLC6A20 receptor panel
2) keep top hits per receptor and aggregate across receptors (robustness)
3) dock the same hit set against SLC6A19 receptor panel
4) apply a selectivity penalty for compounds with strong SLC6A19 scores
5) output ranked shortlist with per-receptor scores and best poses

Optional but recommended:
- redock reference ligands (Proline, Tiagabine) as a sanity check for pocket and grid settings

---

## Results
Summarize:
- chosen screening conformation and why
- pocket summary (size, key residues, differences vs SLC6A19)
- top candidates, key interactions, selectivity rationale

Add a small table:
| Rank | Compound | Interaction score | Specificity score | Key residues | Notes |
|------|----------|-------------------|-------------------|-------------|------|

## Repository structure
Example:
```
.
├── config/
│   └── config.yaml
├── data/
│   ├── structures/
│   ├── sequences/
│   └── compounds/
├── workflow/                  # if using Snakemake
│   ├── rules/
│   └── scripts/
├── src/                       # if packaged as a module
├── results/
├── docs/
└── README.md
```
## Reproducibility
- Pin software versions (requirements.txt or environment.yml or uv.lock)
- Record random seeds where relevant
- Log command lines and config snapshots into results/logs/
- Provide a small example dataset under data/examples/ that runs quickly

## Troubleshooting
Common issues:
- missing docking backend binaries
- incompatible OpenBabel or RDKit versions
- PDB residue numbering mismatches, alignment-to-structure mapping errors
- protonation state mismatches for ligands

## References
List:
- key structures used (PDB IDs)
- core papers on SLC6A20 and SLC6A19 comparison
- docking and screening tools
- datasets
  
Key inputs:
- PDB structures: 8I91, 8WM3
- outward-open model: SIT1_Model_OO
- compound source: DrugBank

Course:
* https://meet-eu-25-26.github.io/
* repository, https://github.com/meet-eu-25-26/

Core tools:
* RDKit, https://www.rdkit.org/
* GROMACS, https://www.gromacs.org/
* AutoDock, https://autodock.scripps.edu/
* fpocket, https://github.com/Discngine/fpocket
* p2rank, https://github.com/rdk/p2rank

## Acknowledgments
- MEET-EU 2025-26 instructors and supervisors
- Shared course material repository contributors

## License
State license, or “Educational use only” if you do not plan to distribute as open source.
