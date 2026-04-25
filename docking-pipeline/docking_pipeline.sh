#!/bin/bash
# =============================================================================
# docking_pipeline.sh
# Full modular molecular docking pipeline: Preparation → Docking → Analysis
# =============================================================================

set -euo pipefail

# --- Terminal Colors ---
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BOLD='\033[1m'; NC='\033[0m'

success() { echo -e "${GREEN}[OK]${NC}    $1"; }
info()    { echo -e "${CYAN}[INFO]${NC}  $1"; }
warn()    { echo -e "${YELLOW}[WARN]${NC}  $1"; }
error()   { echo -e "${RED}[ERROR]${NC} $1"; exit 1; }
header()  { echo -e "\n${BOLD}${CYAN}============================================================\n  $1\n============================================================${NC}"; }

# --- Load Config ---
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${CONFIG_FILE:-$SCRIPT_DIR/config/docking.conf}"

[[ -f "$CONFIG_FILE" ]] || error "Config file not found: $CONFIG_FILE"
source "$CONFIG_FILE"

# --- Conda Setup ---
CONDA_BASE=$(conda info --base 2>/dev/null) || error "Conda not found. Please install Miniconda/Anaconda."
source "$CONDA_BASE/etc/profile.d/conda.sh"

# --- Internal Paths ---
POSES_DIR="$INPUT_FOLDER/poses7"
COMPLEXES_DIR="$INPUT_FOLDER/complexes7"
PROT_RAW="$INPUT_FOLDER/${PROTEIN_NAME}.pdb"
PROT_H="$INPUT_FOLDER/${PROTEIN_NAME}_prepared.pdb"
LIG_RAW="$INPUT_FOLDER/${LIGAND_NAME}.sdf"
LIG_PREP="$INPUT_FOLDER/${LIGAND_NAME}_prepared.sdf"
DOCKED_SDF="$INPUT_FOLDER/${LIGAND_NAME}_docked.sdf"

# --- Step Flags ---
RUN_S1=false; RUN_S2=false; RUN_S3=false
RUN_S4=false; RUN_S5=false; RUN_S6=false; RUN_S7=false

# --- Argument Parsing ---
if [[ $# -eq 0 ]]; then
    echo -e "${BOLD}Usage:${NC} $0 [--run_step1] ... [--run_step7] [--run_all]"
    echo ""
    echo "  --run_step1   Prepare & renumber protein/ligand"
    echo "  --run_step2   Smina docking"
    echo "  --run_step3   Split docked poses"
    echo "  --run_step4   Build protein-ligand complexes"
    echo "  --run_step5   PLIP interaction analysis"
    echo "  --run_step6   Heatmap + PLIF CSV generation"
    echo "  --run_step7   SMILES/molecular features extraction"
    echo "  --run_all     Run all steps sequentially"
    exit 0
fi

for arg in "$@"; do
    case $arg in
        --run_step1) RUN_S1=true ;;
        --run_step2) RUN_S2=true ;;
        --run_step3) RUN_S3=true ;;
        --run_step4) RUN_S4=true ;;
        --run_step5) RUN_S5=true ;;
        --run_step6) RUN_S6=true ;;
        --run_step7) RUN_S7=true ;;
        --run_all)
            RUN_S1=true; RUN_S2=true; RUN_S3=true; RUN_S4=true
            RUN_S5=true; RUN_S6=true; RUN_S7=true ;;
        --config=*)
            CONFIG_FILE="${arg#--config=}"
            [[ -f "$CONFIG_FILE" ]] || error "Config file not found: $CONFIG_FILE"
            source "$CONFIG_FILE" ;;
        *)
            warn "Unknown argument: $arg" ;;
    esac
done

# =============================================================================
# STEP 1: Preparation & Renumbering
# =============================================================================
if [[ "$RUN_S1" = true ]]; then
    header "Step 1 — Protein & Ligand Preparation"

    [[ -f "$PROT_RAW" ]] || error "Protein file not found: $PROT_RAW"
    [[ -f "$LIG_RAW" ]]  || error "Ligand file not found: $LIG_RAW"

    conda activate pmnet

    info "Adding hydrogens to protein..."
    obabel "$PROT_RAW" -O "$PROT_H" -h --quiet

    info "Renumbering residues starting from 2..."
    python3 -c "
with open('$PROT_H', 'r') as f:
    lines = f.readlines()
new_lines, current_old, new_num = [], None, 1
for l in lines:
    if l.startswith(('ATOM', 'TER')):
        rid = l[22:26].strip()
        if rid != current_old:
            current_old = rid
            new_num += 1
        new_lines.append(l[:22] + str(new_num).rjust(4) + l[26:])
    else:
        new_lines.append(l)
with open('$PROT_H', 'w') as f:
    f.writelines(new_lines)
print('Renumbering complete.')
"

    info "Preparing ligand at pH 7.4..."
    obabel "$LIG_RAW" -O "$LIG_PREP" -p 7.4 -k --quiet

    success "Receptor renumbered and ligand prepared."
fi

# =============================================================================
# STEP 2: Smina Docking
# =============================================================================
if [[ "$RUN_S2" = true ]]; then
    header "Step 2 — Smina Molecular Docking"

    [[ -f "$PROT_H" ]]   || error "Prepared protein not found: $PROT_H (run Step 1 first)"
    [[ -f "$LIG_PREP" ]] || error "Prepared ligand not found: $LIG_PREP (run Step 1 first)"

    conda activate smina_env

    SMINA_CMD="${SMINA_BIN:-smina}"
    info "Running Smina docking..."
    $SMINA_CMD \
        -r "$PROT_H" \
        -l "$LIG_PREP" \
        --center_x "$CENTER_X" \
        --center_y "$CENTER_Y" \
        --center_z "$CENTER_Z" \
        --size_x "$SIZE_X" \
        --size_y "$SIZE_Y" \
        --size_z "$SIZE_Z" \
        --exhaustiveness "$EXHAUSTIVENESS" \
        --cpu "$CPU_CORES" \
        --num_modes "$NUM_MODES" \
        -o "$DOCKED_SDF"

    success "Docking complete → $DOCKED_SDF"
fi

# =============================================================================
# STEP 3: Splitting Poses
# =============================================================================
if [[ "$RUN_S3" = true ]]; then
    header "Step 3 — Splitting Docked Poses"

    [[ -f "$DOCKED_SDF" ]] || error "Docked SDF not found: $DOCKED_SDF (run Step 2 first)"

    conda activate pmnet

    rm -rf "$POSES_DIR"
    mkdir -p "$POSES_DIR"
    cd "$POSES_DIR"

    info "Splitting poses from $DOCKED_SDF..."
    obabel "$DOCKED_SDF" -O "${LIGAND_NAME}_pose.pdb" -m -xh --quiet

    for f in "${LIGAND_NAME}_pose"*.pdb; do
        num=$(echo "$f" | tr -dc '0-9')
        padded=$(printf "%03d" $((10#$num)))
        mv "$f" "${LIGAND_NAME}_pose_${padded}.pdb"
    done

    cd - > /dev/null
    POSE_COUNT=$(ls "$POSES_DIR/"*.pdb 2>/dev/null | wc -l | tr -d ' ')
    success "Split $POSE_COUNT poses → $POSES_DIR"
fi

# =============================================================================
# STEP 4: Building Complexes
# =============================================================================
if [[ "$RUN_S4" = true ]]; then
    header "Step 4 — Building Protein-Ligand Complexes"

    [[ -d "$POSES_DIR" ]] || error "Poses directory not found: $POSES_DIR (run Step 3 first)"

    conda activate pmnet

    rm -rf "$COMPLEXES_DIR"
    mkdir -p "$COMPLEXES_DIR"

    POSE_COUNT=0
    for pose_pdb in "$POSES_DIR/${LIGAND_NAME}_pose_"*.pdb; do
        [[ -f "$pose_pdb" ]] || continue
        p_id=$(basename "$pose_pdb" .pdb)
        c_dir="$COMPLEXES_DIR/${PROTEIN_NAME}_${p_id}"
        mkdir -p "$c_dir"

        obabel "$PROT_H" "$pose_pdb" \
            -O "$c_dir/${PROTEIN_NAME}_${p_id}.pdb" \
            -j --quiet

        # Standardize ligand residue name to INH
        sed -i.bak 's/UNL/INH/g; s/LIG/INH/g; s/UNK/INH/g' \
            "$c_dir/${PROTEIN_NAME}_${p_id}.pdb"
        rm -f "$c_dir/${PROTEIN_NAME}_${p_id}.pdb.bak"

        POSE_COUNT=$((POSE_COUNT + 1))
    done

    success "Built $POSE_COUNT complexes → $COMPLEXES_DIR"
fi

# =============================================================================
# STEP 5: PLIP Analysis
# =============================================================================
if [[ "$RUN_S5" = true ]]; then
    header "Step 5 — PLIP Protein-Ligand Interaction Analysis"

    [[ -d "$COMPLEXES_DIR" ]] || error "Complexes directory not found: $COMPLEXES_DIR (run Step 4 first)"
    conda activate pmnet
    COUNT=0
    FAILED=0
    for dir in "$COMPLEXES_DIR"/*/; do
        [ -d "$dir" ] || continue
        c_n=$(basename "$dir"); plip -f "$dir/$c_n.pdb" -t -o "$dir" --breakcomposite &>/dev/null
        [ -f "$dir/report.txt" ] && mv "$dir/report.txt" "$dir/${c_n}_report.txt"
    done
    success "PLIP analysis complete."
fi

# =============================================================================
# STEP 6: Heatmap & PLIF Generation
# =============================================================================
if [[ "$RUN_S6" = true ]]; then
    header "Step 6 — PLIF Heatmap & Interaction Summary"
    conda activate pmnet
    ENV_PYTHON="/Users/aryasmacbook/miniconda3/envs/pmnet/bin/python3" #$(conda run -n pmnet which python3 2>/dev/null || echo "python3")
    if [[ -f "$SCRIPT_DIR/scripts/analyze_interactions.py" ]]; then
        # Use the specific ENV_PYTHON instead of the generic python3
        $ENV_PYTHON "$SCRIPT_DIR/analyze_interactions.py" "$COMPLEXES_DIR"
        success "Heatmap generated using pmnet python."
    else
        error "analyze_interactions.py not found in $SCRIPT_DIR"
    fi
fi

# =============================================================================
# STEP 7: SMILES & Molecular Features Extraction
# =============================================================================
if [[ "$RUN_S7" = true ]]; then
    header "Step 7 — SMILES & Molecular Feature Extraction"

    [[ -d "$COMPLEXES_DIR" ]] || error "Complexes directory not found: $COMPLEXES_DIR (run Steps 3-5 first)"

    conda activate pmnet
    ENV_PYTHON="/Users/aryasmacbook/miniconda3/envs/pmnet/bin/python3" #$(conda run -n pmnet which python3 2>/dev/null || echo "python3")

    SMILES_SCRIPT="$SCRIPT_DIR/scripts/extract_smiles_features.py"
    [[ -f "$SMILES_SCRIPT" ]] || error "Script not found: $SMILES_SCRIPT"

    $ENV_PYTHON "$SMILES_SCRIPT" \
        --poses_dir "$POSES_DIR" \
        --complexes_dir "$COMPLEXES_DIR" \
        --ligand_sdf "$DOCKED_SDF" \
        --output_csv "$COMPLEXES_DIR/smiles_features.csv"

    success "SMILES and molecular features saved → $COMPLEXES_DIR/smiles_features.csv"
fi

echo -e "\n${BOLD}${GREEN}Pipeline finished successfully.${NC}\n"
