# SLC6A20 (SIT1) inhibitor identification project

This repository contains a fully automated structure-based virtual screening pipeline to identify putative inhibitors of the amino acid transporter SLC6A20 (SIT1). The workflow integrates multiple protein conformations (occluded, inward-open, and outward-open), ensemble generation from sequence, consensus pocket detection, and large-scale molecular docking. A key focus is selectivity, achieved by parallel screening against the close homolog SLC6A19 (B0AT1) to deprioritize non-specific binders. The pipeline was applied to a curated DrugBank-derived compound set and identifies chemically diverse, high-affinity, and selective SLC6A20 inhibitor candidates. 

The individual steps of the workflow can be executed independently or run together in a fully automated manner via `main.sh`. In the latter case, a small number of manual steps are required, mainly for quality control and visual inspection.

For more details check out our paper `paper.pdf`. 

Course: **MEET-EU 2025-26**


## Requirements

### System

- Linux or WSL with Python is required.
- Install Python dependencies:

`pip install -r requirements.txt`

### External Tools

The following external tools are required or optional, depending on the workflow:

| Tool          | Purpose                                            | Installation                                                                                                       |
| ------------- | -------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------ |
| GROMACS       | Molecular dynamics simulations                     | [https://www.gromacs.org/](https://www.gromacs.org/)                                                               |
| fpocket       | Pocket detection                                   | `sudo apt install fpocket` (Debian/Ubuntu)                                                                         |
| p2rank        | Pocket detection                                   | Download the release archive and extract it locally                                                                |
| DoGSiteScorer | Pocket detection (web-based tool)                  | Use the [browser tool](https://proteins.plus/) with default settings and upload results to `pockets/res/dogsite3/` |
| AutoDock Vina | Molecular docking                                  | `apt-get -qq install autodock-vina`                                                                                |
| Openbabel     | Convert files for molecular docking                | `apt-get -qq install openbabel`                                                                                    |
| (PyMOL)       | For visual inspection of pockets and conformations | [https://pymol.org/](https://pymol.org/)                                                                           |

## Compounds

Compounds were retrieved from DrugBank Open Data (version 5.1.13), filtered for drug-likeness using Lipinski’s Rule of Five, and clustered by chemical similarity (RDKit/Butina) to obtain a diverse, computationally manageable screening set.

## Conformations

Multiple receptor conformations were considered, including experimentally resolved structures, an outward-open homology model, and sequence-generated ensembles (BioEmu) for both SLC6A20 isoforms to reduce conformational bias.

## Pocket Detection

Binding pockets were identified using DoGSite3, fpocket, and P2Rank. Detected pockets were clustered spatially and merged into consensus pockets shared across tools and conformations. For some conformations, the pockets predicted by all tools can be jointly inspected via the following files using PyMOL:
 - `pockets/res/p2rank/predict_8I91_one_chain/visualizations/8I91_one_chain.pdb_pymol_full.pml`
 - `pockets/res/p2rank/predict_8WM3_one_chain/visualizations/8WM3_one_chain.pdb_pymol_full.pml`
 - `pockets/res/p2rank/predict_SIT1_Model_OO/visualizations/SIT1_Model_OO.pdb_pymol_full.pml`

The spheres are shown using the files `pockets/res/dogsite3/show_spheres.py`, `pockets/res/fpocket/show_spheres.py` and `pockets/res/p2rank/show_spheres.py`. To set a different color for each pocket, set `COLOR = None` in these three files. 

## Docking

All compounds were docked into the consensus pockets using AutoDock Vina. High-affinity hits were filtered automatically, and selected docking results were additionally inspected visually in PyMOL to exclude poses arising from steric artifacts or implausible binding modes. A secondary docking step against SLC6A19 was used to enforce target selectivity.

## References
Course:
* https://meet-eu-25-26.github.io/
* repository, https://github.com/meet-eu-25-26/

## Authors
- Tobias Zillmann ([@tobitoast4](https://github.com/tobitoast4))
- Julia Świątkowska ([@julx666](https://github.com/julx666))
- Julia Karmowska ([@jkarmowska](https://github.com/jkarmowska))
- Justyna Kowalska ([@kovi7](https://github.com/kovi7))
- Zofia Hendrysiak ([@hendrysiakz](https://github.com/hendrysiakz))

@ University of Warsaw
