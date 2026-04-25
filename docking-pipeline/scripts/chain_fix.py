#!/usr/bin/env python3
"""
chain_fix.py
Hard-formats PDB files to ensure consistent ATOM/HETATM records,
chain IDs, and coordinate formatting — required for clean PRODIGY input.

Usage:
    python3 scripts/chain_fix.py --input_dir /path/to/filtered_complexes/
"""

import os
import argparse

AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}


def fix_pdb(path: str) -> int:
    """
    Reformat a single PDB file in-place.

    Returns
    -------
    int : number of lines written (0 if file failed)
    """
    with open(path, "r") as f:
        lines = f.readlines()

    new_lines = []
    skipped = 0

    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            try:
                res_name  = line[17:20].strip()
                atom_name = line[12:16].strip()
                res_seq   = line[22:26].strip()
                x_coord   = float(line[30:38].strip())
                y_coord   = float(line[38:46].strip())
                z_coord   = float(line[46:54].strip())
                element   = line[76:78].strip() if len(line) > 76 else ""

                if not element:
                    # Fallback: first non-digit character of atom name
                    element = "".join(c for c in atom_name if c.isalpha())[:1]

                atom_type = "ATOM  " if res_name in AMINO_ACIDS else "HETATM"
                chain_id  = "A" if res_name in AMINO_ACIDS else "L"

                formatted = (
                    f"{atom_type}{line[6:11]:>5} {atom_name:^4} {res_name:3} "
                    f"{chain_id}{res_seq:>4}    "
                    f"{x_coord:8.3f}{y_coord:8.3f}{z_coord:8.3f}"
                    f"{' ' * 22}{element:>2}  \n"
                )
                new_lines.append(formatted)

            except (ValueError, IndexError):
                skipped += 1
                continue  # Skip malformed records

        elif line.startswith("TER"):
            new_lines.append("TER\n")
        elif line.startswith(("HEADER", "TITLE", "REMARK", "END")):
            new_lines.append(line)

    with open(path, "w") as f:
        f.writelines(new_lines)

    return len(new_lines)


def fix_directory(input_dir: str) -> None:
    """Fix all PDB files in a directory."""
    pdb_files = [f for f in sorted(os.listdir(input_dir)) if f.endswith(".pdb")]

    if not pdb_files:
        print(f"[WARN] No PDB files found in {input_dir}")
        return

    print(f"[INFO] Hard-formatting {len(pdb_files)} PDB files in {input_dir}...")
    ok, failed = 0, 0

    for pdb in pdb_files:
        path = os.path.join(input_dir, pdb)
        lines_written = fix_pdb(path)
        if lines_written > 0:
            print(f"  ✓ Fixed: {pdb} ({lines_written} lines)")
            ok += 1
        else:
            print(f"  ✗ Failed: {pdb}")
            failed += 1

    print(f"\n[Done] {ok} fixed, {failed} failed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Hard-format PDB files for PRODIGY compatibility."
    )
    parser.add_argument(
        "--input_dir",
        required=True,
        help="Directory containing PDB files to fix."
    )
    args = parser.parse_args()

    if not os.path.isdir(args.input_dir):
        print(f"[ERROR] Directory not found: {args.input_dir}")
        raise SystemExit(1)

    fix_directory(args.input_dir)
