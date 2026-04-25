# 🧬 Molecular Docking Pipeline

A modular, reproducible pipeline for small-molecule docking, protein-ligand interaction analysis, and binding affinity prediction.

```
Ligand (.sdf) + Protein (.pdb)
        │
        ▼
┌───────────────────┐
│ Step 1: Prep      │  OpenBabel — add H, pH 7.4, renumber
└────────┬──────────┘
         ▼
┌───────────────────┐
│ Step 2: Docking   │  Smina — exhaustive docking
└────────┬──────────┘
         ▼
┌───────────────────┐
│ Step 3: Split     │  N docked poses → individual PDBs
└────────┬──────────┘
         ▼
┌───────────────────┐
│ Step 4: Complexes │  Merge protein + each pose
└────────┬──────────┘
         ▼
┌───────────────────┐
│ Step 5: PLIP      │  Protein-ligand interaction profiling
└────────┬──────────┘
         ▼
┌───────────────────┐
│ Step 6: PLIF      │  Heatmap + ranked interaction CSV
└────────┬──────────┘
         ▼
┌───────────────────┐
│ Step 7: SMILES    │  SMILES + MW + RDKit descriptors CSV
└───────────────────┘
         │
         ▼
  Downstream (optional)
  ├── extract_top_complexes.py  → top-N PDBs
  ├── chain_fix.py              → PRODIGY-compatible PDBs
  └── prodigy_analysis.py       → ΔG + Kd CSV
```

---

## Table of Contents

- [Requirements](#requirements)
- [Installation](#installation)
- [Configuration](#configuration)
- [Running the Pipeline](#running-the-pipeline)
- [Output Files](#output-files)
- [Downstream Scripts](#downstream-scripts)
- [Troubleshooting](#troubleshooting)

---

## Requirements

| Tool | Version | Purpose |
|------|---------|---------|
| Conda / Miniconda | ≥ 23.x | Environment management |
| OpenBabel | ≥ 3.1 | Structure preparation |
| Smina | latest | Molecular docking |
| PLIP | ≥ 2.x | Interaction profiling |
| RDKit | ≥ 2023 | Molecular descriptors |
| prodigy-lig | latest | Binding affinity |
| Python | 3.10 | Scripts |

### Python Packages (pmnet env)
`pandas`, `numpy`, `seaborn`, `matplotlib`, `rdkit`, `plip`, `prodigy-lig`

---

## Installation

### 1. Clone the Repository

```bash
git clone https://github.com/your-username/docking-pipeline.git
cd docking-pipeline
```

### 2. Create Conda Environments

```bash
# Main analysis environment
conda env create -f config/environment_pmnet.yml

# Smina docking environment
conda env create -f config/environment_smina.yml
```

### 3. Verify Installation

```bash
conda activate pmnet
python3 -c "from rdkit import Chem; print('RDKit OK')"
plip --version
python3 -m prodigy_lig.prodigy_lig --help

conda activate smina_env
smina --version
```

---

## Configuration

Copy and edit the config file:

```bash
cp config/docking.conf config/my_project.conf
```

Edit `config/my_project.conf`:

```bash
# --- Paths ---
INPUT_FOLDER="/absolute/path/to/your/project"
PROTEIN_NAME="7V9B_A"         # filename without .pdb
LIGAND_NAME="compound_01"      # filename without .sdf

# --- Binding Box (from PyMOL or AutoDockTools) ---
CENTER_X=172.785
CENTER_Y=86.355
CENTER_Z=22.278
SIZE_X=20
SIZE_Y=20
SIZE_Z=20

# --- Smina Settings ---
EXHAUSTIVENESS=16
CPU_CORES=4
NUM_MODES=9
```

> **Tip**: To find binding box coordinates, open the protein in PyMOL, select known binding residues, and note their centroid coordinates.

---

## Running the Pipeline

### Run All Steps

```bash
bash docking_pipeline.sh --run_all
```

### Run Individual Steps

```bash
bash docking_pipeline.sh --run_step1             # Preparation
bash docking_pipeline.sh --run_step2             # Docking
bash docking_pipeline.sh --run_step3             # Split poses
bash docking_pipeline.sh --run_step4             # Build complexes
bash docking_pipeline.sh --run_step5             # PLIP analysis
bash docking_pipeline.sh --run_step6             # PLIF heatmap + CSV
bash docking_pipeline.sh --run_step7             # SMILES + descriptors
```

### Use a Custom Config

```bash
bash docking_pipeline.sh --config=/path/to/my_project.conf --run_all
```

### Combine Steps

```bash
bash docking_pipeline.sh --run_step1 --run_step2 --run_step3
```

---

## Output Files

After a full run, your `INPUT_FOLDER` will contain:

```
INPUT_FOLDER/
├── protein_prepared.pdb          # Protonated, renumbered protein
├── ligand_prepared.sdf           # pH-adjusted ligand
├── ligand_docked.sdf             # All docked poses (multi-molecule SDF)
│
├── poses7/                       # Per-pose PDB files
│   ├── ligand_pose_001.pdb
│   ├── ligand_pose_002.pdb
│   └── ...
│
├── complexes7/                   # Per-pose protein-ligand complexes
│   ├── protein_ligand_pose_001/
│   │   ├── protein_ligand_pose_001.pdb
│   │   └── protein_ligand_pose_001_report.txt   # PLIP report
│   └── ...
│
│   # Analysis outputs (in complexes7/)
│   ├── plif_heatmap_final.png          # Interaction heatmap
│   ├── plif_results_matrix.csv         # Binary interaction matrix
│   ├── plif_matched_residues.csv       # Ranked pose summary
│   └── smiles_features.csv             # SMILES + molecular descriptors
```

### `smiles_features.csv` Columns

| Column | Description |
|--------|-------------|
| `rank` | Ranking by PLIF hits + QED |
| `pose_label` | Pose identifier |
| `smiles` | Canonical SMILES string |
| `molecular_weight` | Exact molecular weight (Da) |
| `logP` | Wildman-Crippen logP |
| `hbd` | Hydrogen bond donors |
| `hba` | Hydrogen bond acceptors |
| `tpsa` | Topological polar surface area (Å²) |
| `rotatable_bonds` | Number of rotatable bonds |
| `aromatic_rings` | Number of aromatic rings |
| `fraction_csp3` | Fraction of sp³ carbons |
| `qed` | Quantitative Estimate of Druglikeness |
| `molar_refractivity` | Molar refractivity |
| `formal_charge` | Formal charge |
| `lipinski_ro5` | Lipinski Rule of Five (Pass/Fail) |
| `veber_rule` | Veber oral bioavailability (Pass/Fail) |
| `target_matches_count` | PLIF hits on critical residues |
| `exact_interacting_residues` | Which critical residues were hit |
| `total_contacts` | Total residue contacts |

---

## Downstream Scripts

These scripts run **after** the main pipeline, on selected top poses.

### Extract Top Complexes

```bash
python3 scripts/extract_top_complexes.py \
    --complexes_dir /path/to/complexes7 \
    --destination   /path/to/top_complexes \
    --top_n         32
```

### Fix PDB Chain Formatting (for PRODIGY)

```bash
python3 scripts/chain_fix.py \
    --input_dir /path/to/top_complexes
```

### PRODIGY Binding Affinity

```bash
python3 scripts/prodigy_analysis.py \
    --input_dir  /path/to/top_complexes \
    --output_csv /path/to/binding_affinities.csv \
    --python_bin /path/to/conda/envs/pmnet/bin/python3
```

`binding_affinities.csv` columns: `rank`, `Complex`, `Delta_G_kcal_mol`, `Kd_Molar`, `Kd_uM`, `Kd_nM`

---

## Critical Residues

To define which residues to highlight in the PLIF heatmap, edit `scripts/analyze_interactions.py`:

```python
DEFAULT_TARGET_RESIDUES = [38, 49, 56, 53, 129, 130, 175, 226, 182]
```

Or pass them at runtime:

```bash
python3 scripts/analyze_interactions.py /path/to/complexes7 \
    --target 38 49 56 130 175
```

> **Note**: Residue numbers correspond to PLIP's internal numbering (0-indexed from renumbering step). The heatmap displays them shifted by +1 for biological convention.

---

## Troubleshooting

| Problem | Solution |
|---------|----------|
| `conda: command not found` | Install Miniconda, add to `$PATH` |
| `smina: command not found` | `conda activate smina_env` or set `SMINA_BIN` in config |
| PLIP produces no report | Check PDB has chains A (protein) and L (ligand), residue named INH |
| RDKit import error | `conda install -c conda-forge rdkit` in pmnet env |
| `sed -i` fails on macOS | Script uses `sed -i.bak` for macOS compatibility |
| PRODIGY returns no output | Ensure `chain_fix.py` was run; check chain IDs A and L |

---

## Repository Structure

```
docking-pipeline/
├── docking_pipeline.sh            # Main pipeline entrypoint
├── config/
│   ├── docking.conf               # Template configuration
│   ├── environment_pmnet.yml      # Conda env for analysis
│   └── environment_smina.yml      # Conda env for docking
├── scripts/
│   ├── analyze_interactions.py    # PLIF heatmap + CSV
│   ├── extract_smiles_features.py # SMILES + RDKit descriptors
│   ├── extract_top_complexes.py   # Copy top-N ranked PDBs
│   ├── chain_fix.py               # PDB formatting for PRODIGY
│   └── prodigy_analysis.py        # Batch binding affinity
├── docs/
│   └── pipeline_overview.md       # Detailed methodology notes
└── README.md
```

---

## Citation

If you use this pipeline, please cite:

- **Smina**: Koes et al., *J. Chem. Inf. Model.* 2013
- **PLIP**: Salentin et al., *Nucleic Acids Res.* 2015
- **PRODIGY-LIG**: Vangone et al., *Bioinformatics* 2019
- **RDKit**: Landrum, *RDKit: Open-Source Cheminformatics*

---

## License

MIT License. See `LICENSE` for details.
