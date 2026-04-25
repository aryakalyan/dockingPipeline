#!/usr/bin/env python3
"""
analyze_interactions.py
Parses PLIP interaction reports, generates a PLIF heatmap,
and outputs ranked CSV summaries.
"""

import os
import re
import sys
import argparse
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# --- Default Critical Residues (0-indexed residue numbers from PLIP output) ---
DEFAULT_TARGET_RESIDUES = [38, 49, 56, 53, 129, 130, 175, 226, 182]


def parse_plip_report(filepath: str) -> dict:
    """
    Parse a PLIP plain-text report and extract all interacting residue numbers.

    Parameters
    ----------
    filepath : str
        Path to a PLIP _report.txt file.

    Returns
    -------
    dict with key "ALL" → set of residue numbers (int)
    """
    interactions = {"ALL": set()}
    resnr_pattern = re.compile(r'\|\s*(\d+)\s*\|\s*[A-Z]{3}\s*\|\s*[A-Z]\s*\|')
    try:
        with open(filepath, "r") as fh:
            for line in fh:
                m = resnr_pattern.search(line)
                if m:
                    interactions["ALL"].add(int(m.group(1)))
    except Exception as e:
        print(f"[WARN] Cannot read {filepath}: {e}")
    return interactions


def run_analysis(
    complex_folder: str,
    target_residues: list,
    prefix: str = "plif"
) -> None:
    """
    Run full PLIF analysis: parse reports, build matrix, plot heatmap, save CSVs.

    Parameters
    ----------
    complex_folder : str
        Directory containing per-pose subdirectories with PLIP _report.txt files.
    target_residues : list of int
        Residue numbers to highlight in red on the heatmap.
    prefix : str
        Prefix for output file names.
    """
    all_data = {}
    print(f"\n[1/4] Scanning: {complex_folder}")

    for root, _, files in os.walk(complex_folder):
        for fname in sorted(files):
            if fname.endswith("_report.txt"):
                fpath = os.path.join(root, fname)
                pose_id = fname.replace("_report.txt", "")
                data = parse_plip_report(fpath)
                if data["ALL"]:
                    all_data[pose_id] = data["ALL"]

    if not all_data:
        print("[ERROR] No PLIP report data found. Did Step 5 run successfully?")
        sys.exit(1)

    print(f"[2/4] Building interaction matrix from {len(all_data)} poses...")

    # Build binary matrix
    all_residues = sorted(set().union(*all_data.values()))
    poses_sorted = sorted(all_data.keys())
    matrix = [
        [1 if res in all_data[pose] else 0 for res in all_residues]
        for pose in poses_sorted
    ]
    df = pd.DataFrame(matrix, index=poses_sorted, columns=all_residues)

    # --- Heatmap ---
    print("[3/4] Generating heatmap...")
    fig_w = max(14, len(all_residues) * 0.6)
    fig_h = max(8, len(df) * 0.3)
    plt.figure(figsize=(fig_w, fig_h))

    # Shift column labels by +1 for display (PLIP is 0-based internally)
    shifted_labels = [str(res + 1) for res in df.columns]
    ax = sns.heatmap(
        df,
        annot=False,
        cmap="YlGnBu",
        cbar=True,
        cbar_kws={"label": "Interaction Present"},
        linewidths=0.5,
        linecolor="#eeeeee",
        xticklabels=shifted_labels,
    )

    # Highlight critical residues with red borders
    highlighted = 0
    for i, res_num in enumerate(df.columns):
        if res_num in target_residues:
            ax.add_patch(
                mpatches.Rectangle(
                    (i, 0), 1, len(df),
                    fill=False, edgecolor="crimson", lw=2.5, zorder=3
                )
            )
            highlighted += 1

    plt.title(
        "Protein-Ligand Interaction Fingerprint (PLIF)\n"
        f"(Red borders = {highlighted} critical residues)",
        fontsize=14, fontweight="bold", pad=20
    )
    plt.xlabel("Residue Number (Display +1 offset)", fontsize=12)
    plt.ylabel("Pose ID", fontsize=12)
    plt.xticks(rotation=90, fontsize=7)
    plt.yticks(fontsize=7)
    plt.tight_layout()

    heatmap_path = os.path.join(complex_folder, f"{prefix}_heatmap_final.png")
    plt.savefig(heatmap_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  ✓ Heatmap saved → {heatmap_path}")

    # --- Matrix CSV ---
    matrix_path = os.path.join(complex_folder, f"{prefix}_results_matrix.csv")
    df.to_csv(matrix_path)
    print(f"  ✓ Interaction matrix → {matrix_path}")

    # --- Summary CSV ---
    print("[4/4] Writing ranked summary...")
    results = []
    for pose in poses_sorted:
        row = df.loc[pose]
        exact_hits = [
            res for res in target_residues
            if res in df.columns and row[res] == 1
        ]
        all_interacting = sorted(all_data[pose])

        results.append({
            "pose": pose,
            "target_matches_count": len(exact_hits),
            "exact_interacting_residues": ", ".join(map(str, exact_hits)),
            "all_interacting_residues": ", ".join(map(str, all_interacting)),
            "total_contacts": len(all_interacting),
        })

    result_df = (
        pd.DataFrame(results)
        .sort_values(
            by=["target_matches_count", "total_contacts"],
            ascending=False
        )
        .reset_index(drop=True)
    )
    summary_path = os.path.join(complex_folder, f"{prefix}_matched_residues.csv")
    result_df.to_csv(summary_path, index=False)
    print(f"  ✓ Ranked summary  → {summary_path}")

    print(f"\nAnalysis complete. Top pose: {result_df.iloc[0]['pose']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Analyze PLIP reports and generate PLIF heatmap + CSV summaries."
    )
    parser.add_argument(
        "complex_folder",
        help="Path to directory containing per-pose PLIP report subdirectories."
    )
    parser.add_argument(
        "--target",
        nargs="+",
        type=int,
        default=DEFAULT_TARGET_RESIDUES,
        help="Space-separated list of critical residue numbers to highlight."
    )
    parser.add_argument(
        "--prefix",
        default="plif",
        help="Output file prefix (default: plif)."
    )
    args = parser.parse_args()

    run_analysis(args.complex_folder, args.target, args.prefix)
