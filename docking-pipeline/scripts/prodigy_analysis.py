#!/usr/bin/env python3
"""
prodigy_analysis.py
Runs PRODIGY on a set of protein-ligand complex PDB files and extracts
binding free energies (ΔG) and dissociation constants (Kd).

Usage:
    python3 scripts/prodigy_analysis.py \\
        --input_dir  /path/to/filtered_complexes \\
        --output_csv /path/to/binding_affinities.csv \\
        --python_bin /path/to/conda/envs/pmnet/bin/python3
"""

import os
import sys
import math
import argparse
import subprocess

import pandas as pd

# Physical constants
R_KCAL = 0.0019872   # kcal / (mol · K)
T_KELVIN = 298.15    # Room temperature


def calculate_kd(delta_g: float) -> float:
    """Calculate dissociation constant Kd from ΔG (kcal/mol)."""
    return math.exp(delta_g / (R_KCAL * T_KELVIN))


def run_prodigy_on_pdb(pdb_path: str, python_bin: str) -> float | None:
    """
    Run PRODIGY on a single PDB file and return ΔG (kcal/mol) or None.

    PRODIGY is invoked as a Python module:
        python3 -m prodigy_lig.prodigy_lig -i <pdb> -c A L:INH
    """
    cmd = [
        python_bin,
        "-m", "prodigy_lig.prodigy_lig",
        "-i", pdb_path,
        "-c", "A", "L:INH",
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        output = proc.stdout.strip()
        lines = [l for l in output.split("\n") if l.strip()]
        if not lines:
            return None
        # The last non-empty line contains the ΔG as its last token
        last_tokens = lines[-1].split()
        dg = float(last_tokens[-1])
        return dg
    except (subprocess.TimeoutExpired, ValueError, IndexError):
        return None
    except Exception:
        return None


def run_prodigy_batch(
    input_dir: str,
    output_csv: str,
    python_bin: str,
) -> None:
    """
    Run PRODIGY on all PDB files in input_dir and save results to output_csv.

    Parameters
    ----------
    input_dir  : Directory of complex PDB files (output of chain_fix.py).
    output_csv : Path for the output CSV file.
    python_bin : Full path to the Python executable with prodigy_lig installed.
    """
    if not os.path.isdir(input_dir):
        print(f"[ERROR] Input directory not found: {input_dir}")
        sys.exit(1)

    pdbs = sorted(f for f in os.listdir(input_dir) if f.endswith(".pdb"))
    if not pdbs:
        print(f"[ERROR] No PDB files found in {input_dir}")
        sys.exit(1)

    print(f"[INFO] Running PRODIGY on {len(pdbs)} complexes...")
    results = []
    ok, failed = 0, 0

    for pdb in pdbs:
        pdb_path = os.path.join(input_dir, pdb)
        dg = run_prodigy_on_pdb(pdb_path, python_bin)

        if dg is not None:
            kd = calculate_kd(dg)
            results.append({
                "Complex":            pdb,
                "Delta_G_kcal_mol":   round(dg, 3),
                "Kd_Molar":           f"{kd:.2e}",
                "Kd_uM":              round(kd * 1_000_000, 2),
                "Kd_nM":              round(kd * 1_000_000_000, 2),
            })
            print(f"  ✅ {pdb}  ΔG = {dg:.3f} kcal/mol  Kd = {kd:.2e} M")
            ok += 1
        else:
            print(f"  ❌ {pdb}  — could not parse PRODIGY output")
            failed += 1

    if not results:
        print("\n[ERROR] No data collected. Check that prodigy_lig is installed "
              "in your Conda environment.")
        sys.exit(1)

    df = (
        pd.DataFrame(results)
        .sort_values("Delta_G_kcal_mol", ascending=True)
        .reset_index(drop=True)
    )
    df.insert(0, "rank", df.index + 1)
    df.to_csv(output_csv, index=False)

    print(f"\n{'='*55}")
    print(f"  PRODIGY Binding Affinity Analysis Complete")
    print(f"{'='*55}")
    print(f"  Complexes analysed : {ok}")
    print(f"  Failed             : {failed}")
    print(f"  Best ΔG            : {df.iloc[0]['Delta_G_kcal_mol']} kcal/mol")
    print(f"  Results saved      : {output_csv}")
    print(f"{'='*55}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Batch PRODIGY binding affinity analysis for docked complexes."
    )
    parser.add_argument(
        "--input_dir",
        required=True,
        help="Directory of complex PDB files (chain_fix.py output)."
    )
    parser.add_argument(
        "--output_csv",
        default="binding_affinities.csv",
        help="Output CSV path (default: binding_affinities.csv)."
    )
    parser.add_argument(
        "--python_bin",
        default="python3",
        help="Full path to Python executable with prodigy_lig installed."
    )
    args = parser.parse_args()

    run_prodigy_batch(
        input_dir=args.input_dir,
        output_csv=args.output_csv,
        python_bin=args.python_bin,
    )
