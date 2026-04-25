# Pipeline Overview & Methodology

## 1. Molecular Preparation (Step 1)

### Protein
- **Hydrogen addition**: OpenBabel adds missing hydrogen atoms at physiological pH.
- **Renumbering**: Residues are renumbered sequentially starting from 2 to ensure compatibility with downstream PLIP parsing. This matters because PDB files from the Protein Data Bank often have non-sequential, insertion-code, or SEQRES-mismatched numbering.

### Ligand
- **Protonation state**: `obabel -p 7.4` adjusts ionizable groups to their dominant state at pH 7.4 using OpenBabel's Gasteiger charge model.
- **Format**: Input ligand must be an `.sdf` file. Multi-conformer SDF files are accepted; Smina will use the first conformer as the starting pose.

---

## 2. Molecular Docking (Step 2)

Smina is a fork of AutoDock Vina with improved scoring function flexibility.

### Key Parameters
| Parameter | Config Key | Notes |
|-----------|-----------|-------|
| Binding box center | `CENTER_X/Y/Z` | Angstroms, from PyMOL or AutoDockTools |
| Box size | `SIZE_X/Y/Z` | Angstroms — should enclose entire binding pocket |
| Exhaustiveness | `EXHAUSTIVENESS` | Higher = slower, more thorough (16 is good) |
| CPU cores | `CPU_CORES` | Set to `nproc` for full parallelism |
| Output modes | `NUM_MODES` | Number of distinct poses to retain |

### Defining the Binding Box
Open the apo protein in PyMOL:
```
PyMOL> select bs, resi 38+49+56+130+175 and chain A
PyMOL> center bs
PyMOL> get_view
```
Read off the camera center coordinates. Alternatively, use AutoDockTools' `prepare_gpf4.py` to auto-detect the binding site.

---

## 3. Pose Splitting (Step 3)

The multi-pose SDF output from Smina is split into individual PDB files using OpenBabel with the `-m` (multi) flag. Files are zero-padded to three digits (`_001`, `_002`...) to ensure correct alphanumeric sorting in downstream steps.

---

## 4. Complex Building (Step 4)

Each split pose is merged with the prepared protein using OpenBabel's `-j` (join) flag. The ligand residue name is standardized to `INH` (inhibitor) for PLIP compatibility:

```bash
sed -i 's/UNL/INH/g; s/LIG/INH/g; s/UNK/INH/g' complex.pdb
```

> The specific residue name (`INH`) is required by PRODIGY-LIG for chain interface detection.

---

## 5. Protein-Ligand Interaction Profiling — PLIP (Step 5)

PLIP (Protein-Ligand Interaction Profiler) detects and classifies:
- Hydrogen bonds
- Hydrophobic contacts
- Salt bridges
- π-stacking (face-to-face and edge-to-face)
- π-cation interactions
- Water bridges
- Metal coordination

PLIP is run with `--breakcomposite` to prevent it from treating chain breaks as separate molecules. The output `report.txt` is renamed to `{complex_name}_report.txt` for clarity.

---

## 6. PLIF Analysis & Heatmap (Step 6)

### Parsing
PLIP's plain-text report table format is parsed with a regex that extracts residue numbers from pipe-delimited interaction tables:
```
| RESNR | RESTYPE | RESCHAIN | ...
```

### Matrix Construction
A binary matrix is built:
- **Rows**: poses
- **Columns**: all residues observed to interact across any pose
- **Values**: 1 = interaction present, 0 = absent

### Heatmap
- Color map: `YlGnBu` (yellow = 0, dark blue = 1)
- Residue numbers shifted by +1 on display axis (biological convention)
- Critical residues highlighted with red `Rectangle` patches (no fill, crimson border)

### Output CSVs
| File | Contents |
|------|----------|
| `plif_results_matrix.csv` | Full binary interaction matrix |
| `plif_matched_residues.csv` | Per-pose ranked summary with hit counts |

---

## 7. SMILES & Molecular Feature Extraction (Step 7)

### SMILES Source Priority
1. **Docked SDF** (most reliable — Smina preserves connectivity from input)
2. **Per-pose PDB files** (fallback via RDKit PDB reader)

### Descriptors Computed
All descriptors use RDKit. Key ones:

| Descriptor | Description | Drug Rule |
|-----------|-------------|----------|
| `molecular_weight` | Exact MW (Da) | Lipinski ≤ 500 |
| `logP` | Lipophilicity | Lipinski ≤ 5 |
| `hbd` | H-bond donors | Lipinski ≤ 5 |
| `hba` | H-bond acceptors | Lipinski ≤ 10 |
| `tpsa` | Polar surface area (Å²) | Veber ≤ 140 |
| `rotatable_bonds` | Flexibility | Veber ≤ 10 |
| `qed` | Drug-likeness score (0–1) | Higher = better |
| `fraction_csp3` | 3D character | ADME predictor |

### Druglikeness Filters
- **Lipinski Rule of Five**: A molecule passes if it violates ≤ 1 of the 4 rules (MW, logP, HBD, HBA).
- **Veber Rules**: TPSA ≤ 140 Å² AND rotatable bonds ≤ 10 for predicted oral bioavailability.

---

## 8. Downstream: Top Complex Extraction

The `plif_matched_residues.csv` is used to rank and select poses, sorted by:
1. `target_matches_count` (hits on pharmacophore residues) — descending
2. `total_contacts` (breadth of engagement) — descending

Top-N PDB files are copied with rank-prefixed filenames for easy comparison in PyMOL:
```
Rank_01_Hits_7_protein_ligand_pose_047.pdb
Rank_02_Hits_6_protein_ligand_pose_023.pdb
...
```

---

## 9. PDB Chain Fixing (`chain_fix.py`)

PRODIGY-LIG requires strict PDB format:
- `ATOM` records for standard amino acids (chain A)
- `HETATM` records for ligand atoms (chain L)
- Consistent coordinate formatting to 3 decimal places

`chain_fix.py` enforces this with hard-coded formatting strings, ensuring interoperability with PRODIGY.

---

## 10. Binding Affinity Prediction — PRODIGY (Downstream)

PRODIGY-LIG estimates binding free energy using:
- Interface contact statistics (charged–charged, charged–apolar, apolar–apolar)
- Machine-learning model trained on PDBbind data

Output:
- **ΔG** (kcal/mol): Binding free energy. More negative = tighter binding.
- **Kd** (M): Dissociation constant, computed as:
  ```
  Kd = exp(ΔG / RT)  where R = 0.0019872 kcal/(mol·K), T = 298.15 K
  ```

Results are sorted from most to least favorable (lowest ΔG first).

---

## Recommended Workflow for Hit Prioritization

1. Run Steps 1–7 (`--run_all`)
2. Review `plif_matched_residues.csv` — which poses hit the most critical residues?
3. Review `smiles_features.csv` — which poses have good QED and pass Lipinski?
4. Cross-reference: poses that rank highly on both interaction profile **and** drug-likeness are priority candidates.
5. Run `extract_top_complexes.py` → `chain_fix.py` → `prodigy_analysis.py` for binding affinity confirmation.
6. Open top complexes in PyMOL for visual inspection.
