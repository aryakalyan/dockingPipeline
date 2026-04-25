#!/usr/bin/env python3
"""
extract_top_complexes.py
Reads the ranked PLIF summary CSV and copies the top-N complex PDB files
into a clean destination directory for downstream analysis (e.g., PRODIGY, PyMOL).

Usage:
    python3 scripts/extract_top_complexes.py \\
        --complexes_dir /path/to/complexes7 \\
        --destination   /path/to/filtered_output \\
        --top_n         32
"""

import os
import argparse
import shutil

import pandas as pd


def extract_complexes(
    complexes_dir: str,
    destination_dir: str,
    top_n: int,
    csv_report: str | None = None,
) -> None:
    """
    Copy top-ranked complex PDB files to a destination directory.

    Parameters
    ----------
    complexes_dir  : Path to complexes7 output from Step 4.
    destination_dir: Where to copy the ranked PDB files.
    top_n          : Number of top complexes to extract.
    csv_report     : Path to plif_matched_residues.csv (auto-detected if None).
    """
    # Auto-detect CSV
    if csv_report is None:
        csv_report = os.path.join(complexes_dir, "plif_matched_residues.csv")

    if not os.path.exists(csv_report):
        print(f"[ERROR] PLIF CSV not found: {csv_report}")
        print("        Run Step 6 (heatmap + PLIF analysis) first.")
        raise SystemExit(1)

    # Prepare destination
    if os.path.exists(destination_dir):
        shutil.rmtree(destination_dir)
    os.makedirs(destination_dir)

    df = pd.read_csv(csv_report)
    print(f"[INFO] Extracting top {top_n} complexes → {destination_dir}")
    print(f"       Source CSV: {csv_report}")
    print(f"       Total poses in ranking: {len(df)}\n")

    count, missing = 0, 0

    for i, row in df.iterrows():
        if count >= top_n:
            break

        pose_id = row["pose"]
        matches = int(row.get("target_matches_count", 0))
        source_pdb = os.path.join(complexes_dir, pose_id, f"{pose_id}.pdb")
        rank = i + 1
        dest_filename = f"Rank_{rank:02d}_Hits_{matches}_{pose_id}.pdb"
        dest_path = os.path.join(destination_dir, dest_filename)

        if os.path.exists(source_pdb):
            shutil.copy2(source_pdb, dest_path)
            print(f"  ✅ Rank {rank:02d}  [{matches} hits]  {dest_filename}")
            count += 1
        else:
            print(f"  ❌ Missing: {source_pdb}")
            missing += 1

    print(f"\n[Done] Extracted {count} complexes. {missing} files not found.")
    print(f"       Open {destination_dir} in PyMOL or run chain_fix.py next.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Copy top-N ranked complex PDB files for downstream analysis."
    )
    parser.add_argument(
        "--complexes_dir",
        required=True,
        help="Directory containing per-pose complex subdirectories (Step 4 output)."
    )
    parser.add_argument(
        "--destination",
        required=True,
        help="Directory to copy the ranked PDB files into."
    )
    parser.add_argument(
        "--top_n",
        type=int,
        default=32,
        help="Number of top complexes to extract (default: 32)."
    )
    parser.add_argument(
        "--csv_report",
        default=None,
        help="Path to plif_matched_residues.csv (auto-detected if omitted)."
    )
    args = parser.parse_args()

    extract_complexes(
        complexes_dir=args.complexes_dir,
        destination_dir=args.destination,
        top_n=args.top_n,
        csv_report=args.csv_report,
    )
