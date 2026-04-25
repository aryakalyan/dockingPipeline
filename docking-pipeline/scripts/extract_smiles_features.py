#!/usr/bin/env python3
"""
extract_smiles_features.py
Extracts SMILES strings and computes molecular descriptors (RDKit)
for all docked poses. Outputs a ranked CSV with physicochemical properties.
"""

import os
import sys
import argparse
import warnings
from pathlib import Path

import pandas as pd

try:
    from rdkit import Chem
    from rdkit.Chem import (
        Descriptors, rdMolDescriptors, AllChem, Draw, QED
    )
    from rdkit.Chem.rdMolDescriptors import (
        CalcTPSA, CalcNumRotatableBonds, CalcNumHBD, CalcNumHBA,
        CalcNumAromaticRings, CalcNumRings
    )
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")  # Suppress RDKit warnings
except ImportError:
    print("[ERROR] RDKit not found. Install with: conda install -c conda-forge rdkit")
    sys.exit(1)

warnings.filterwarnings("ignore")


# ---------------------------------------------------------------------------
# Core descriptor computation
# ---------------------------------------------------------------------------

DESCRIPTOR_FUNCTIONS = {
    "molecular_weight":       Descriptors.ExactMolWt,
    "logP":                   Descriptors.MolLogP,
    "hbd":                    CalcNumHBD,
    "hba":                    CalcNumHBA,
    "tpsa":                   CalcTPSA,
    "rotatable_bonds":        CalcNumRotatableBonds,
    "aromatic_rings":         CalcNumAromaticRings,
    "num_rings":              CalcNumRings,
    "num_heavy_atoms":        Descriptors.HeavyAtomCount,
    "num_stereo_centers":     rdMolDescriptors.CalcNumAtomStereoCenters,
    "fraction_csp3":          rdMolDescriptors.CalcFractionCSP3,
    "qed":                    QED.qed,
    "molar_refractivity":     Descriptors.MolMR,
    "num_heteroatoms":        rdMolDescriptors.CalcNumHeteroatoms,
    "formal_charge":          Chem.GetFormalCharge,
}

LIPINSKI_COLS = ["molecular_weight", "logP", "hbd", "hba"]


def mol_from_pdb(pdb_path: str):
    """Attempt to load a molecule from a PDB file."""
    try:
        mol = Chem.MolFromPDBFile(pdb_path, sanitize=True, removeHs=True)
        return mol
    except Exception:
        return None


def mol_from_sdf_block(sdf_block: str):
    """Parse a single SDF block into an RDKit Mol."""
    try:
        mol = Chem.MolFromMolBlock(sdf_block, sanitize=True, removeHs=True)
        return mol
    except Exception:
        return None


def compute_descriptors(mol) -> dict:
    """Compute all physicochemical descriptors for a molecule."""
    if mol is None:
        return {k: None for k in DESCRIPTOR_FUNCTIONS}
    result = {}
    for name, fn in DESCRIPTOR_FUNCTIONS.items():
        try:
            result[name] = round(fn(mol), 4)
        except Exception:
            result[name] = None
    return result


def passes_lipinski(row: dict) -> str:
    """Return 'Pass' / 'Fail' for Lipinski's Rule of Five."""
    try:
        violations = sum([
            row.get("molecular_weight", 9999) > 500,
            row.get("logP", 9999) > 5,
            row.get("hbd", 9999) > 5,
            row.get("hba", 9999) > 10,
        ])
        return "Pass" if violations <= 1 else "Fail"
    except Exception:
        return "Unknown"


def passes_veber(row: dict) -> str:
    """Return 'Pass' / 'Fail' for Veber oral bioavailability rules."""
    try:
        return "Pass" if (
            row.get("rotatable_bonds", 9999) <= 10 and
            row.get("tpsa", 9999) <= 140
        ) else "Fail"
    except Exception:
        return "Unknown"


# ---------------------------------------------------------------------------
# SDF Pose Iteration
# ---------------------------------------------------------------------------

def iter_sdf_mols(sdf_path: str):
    """Yield (index, SMILES, mol) tuples from a multi-molecule SDF file."""
    supplier = Chem.SDMolSupplier(sdf_path, sanitize=True, removeHs=True)
    for i, mol in enumerate(supplier):
        if mol is None:
            yield i + 1, None, None
            continue
        try:
            smiles = Chem.MolToSmiles(mol, canonical=True)
        except Exception:
            smiles = None
        yield i + 1, smiles, mol


# ---------------------------------------------------------------------------
# Main extraction function
# ---------------------------------------------------------------------------

def extract_smiles_features(
    poses_dir: str,
    complexes_dir: str,
    ligand_sdf: str,
    output_csv: str,
) -> None:
    """
    Extract SMILES and molecular descriptors for all docked poses.

    Priority order for molecule source:
      1. Original docked SDF (most reliable connectivity)
      2. Per-pose PDB files in poses_dir
      3. Complex PDB files in complexes_dir (ligand residue INH)

    Parameters
    ----------
    poses_dir    : Directory of per-pose PDB files from Step 3.
    complexes_dir: Directory of complex subdirectories from Step 4.
    ligand_sdf   : Path to the multi-pose docked SDF from Step 2.
    output_csv   : Path to write the final CSV.
    """
    records = []
    plif_csv = os.path.join(complexes_dir, "plif_matched_residues.csv")

    # Load PLIF ranking if available
    plif_df = None
    if os.path.exists(plif_csv):
        try:
            plif_df = pd.read_csv(plif_csv).set_index("pose")
            print(f"[INFO] PLIF ranking loaded from {plif_csv}")
        except Exception as e:
            print(f"[WARN] Could not load PLIF CSV: {e}")

    # --- Primary source: docked SDF ---
    if os.path.exists(ligand_sdf):
        print(f"[1/2] Reading poses from SDF: {ligand_sdf}")
        for pose_num, smiles, mol in iter_sdf_mols(ligand_sdf):
            pose_label = f"pose_{pose_num:03d}"
            descs = compute_descriptors(mol)
            record = {
                "pose_index": pose_num,
                "pose_label": pose_label,
                "smiles": smiles,
                **descs,
                "lipinski_ro5": passes_lipinski(descs),
                "veber_rule": passes_veber(descs),
            }

            # Merge PLIF data if available
            # Try to find matching pose key in plif_df
            if plif_df is not None:
                matched_key = next(
                    (k for k in plif_df.index if f"pose_{pose_num:03d}" in k),
                    None
                )
                if matched_key:
                    record["target_matches_count"] = plif_df.loc[matched_key, "target_matches_count"]
                    record["exact_interacting_residues"] = plif_df.loc[matched_key, "exact_interacting_residues"]
                    record["total_contacts"] = plif_df.loc[matched_key, "total_contacts"]

            records.append(record)

    elif os.path.exists(poses_dir):
        # Fallback: read from per-pose PDB files
        print(f"[1/2] SDF not found. Reading pose PDBs from: {poses_dir}")
        pose_files = sorted(Path(poses_dir).glob("*.pdb"))
        for pdb_path in pose_files:
            mol = mol_from_pdb(str(pdb_path))
            smiles = Chem.MolToSmiles(mol, canonical=True) if mol else None
            pose_label = pdb_path.stem
            descs = compute_descriptors(mol)
            records.append({
                "pose_index": None,
                "pose_label": pose_label,
                "smiles": smiles,
                **descs,
                "lipinski_ro5": passes_lipinski(descs),
                "veber_rule": passes_veber(descs),
            })
    else:
        print("[ERROR] No SDF or poses directory found. Run Steps 2 and 3 first.")
        sys.exit(1)

    if not records:
        print("[ERROR] No molecules extracted.")
        sys.exit(1)

    # --- Build DataFrame ---
    print(f"[2/2] Processed {len(records)} poses. Writing CSV...")
    df = pd.DataFrame(records)

    # Sort by PLIF hits first (if available), then QED
    sort_cols = []
    if "target_matches_count" in df.columns:
        sort_cols.append("target_matches_count")
    sort_cols.append("qed")
    df = df.sort_values(sort_cols, ascending=[False] * len(sort_cols)).reset_index(drop=True)
    df.insert(0, "rank", df.index + 1)

    os.makedirs(os.path.dirname(output_csv) if os.path.dirname(output_csv) else ".", exist_ok=True)
    df.to_csv(output_csv, index=False)

    # Print quick summary
    print(f"\n{'='*55}")
    print(f"  SMILES + Molecular Features Extraction Complete")
    print(f"{'='*55}")
    print(f"  Poses processed : {len(df)}")
    print(f"  Output CSV      : {output_csv}")
    print(f"  Columns         : {', '.join(df.columns.tolist())}")
    if "lipinski_ro5" in df.columns:
        passing = (df["lipinski_ro5"] == "Pass").sum()
        print(f"  Lipinski Pass   : {passing}/{len(df)}")
    print(f"{'='*55}\n")


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Extract SMILES & molecular descriptors for docked poses."
    )
    parser.add_argument(
        "--poses_dir",
        required=True,
        help="Directory containing per-pose PDB files (Step 3 output)."
    )
    parser.add_argument(
        "--complexes_dir",
        required=True,
        help="Directory containing complex subdirectories (Step 4 output)."
    )
    parser.add_argument(
        "--ligand_sdf",
        required=True,
        help="Multi-pose docked SDF file (Step 2 output)."
    )
    parser.add_argument(
        "--output_csv",
        default="smiles_features.csv",
        help="Path for the output CSV file."
    )
    args = parser.parse_args()

    extract_smiles_features(
        poses_dir=args.poses_dir,
        complexes_dir=args.complexes_dir,
        ligand_sdf=args.ligand_sdf,
        output_csv=args.output_csv,
    )
