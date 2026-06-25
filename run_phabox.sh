#!/bin/zsh

# ==============================================================================
# SLURM DIRECTIVES
# ==============================================================================
#SBATCH --job-name=phabox
#SBATCH --output=phabox_logs/phabox_%A_%a.out
#SBATCH --error=phabox_logs/phabox_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:rtx2080:1
#SBATCH --array=0-9%2    # Keep this 0-based (Slurm doesn't care about your shell)

# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

INPUT_DIR="/sci/labs/morani/morani/icore-data/lab/Projects/isolates_MOBILE_test/data/Assembly/assembly_output"
CONDA_ENV_NAME="phabox_env"

# ==============================================================================
# ZSH LOGIC
# ==============================================================================

# 1. Setup Environment
# Note: sourcing .zshrc is often needed to get 'conda' accessible in non-interactive scripts
source /cs/usr/nimrodshai/.zshrc
module load spack nvidia
mamba activate $CONDA_ENV_NAME

# 2. Map Array ID to Directory (ZSH STYLE)
# We use Zsh glob qualifiers: (/) = dirs only, (on) = order by name
SAMPLE_DIRS=( "$INPUT_DIR"/*(/on) )

# 3. Handle the Index Offset
# SLURM gives 0, 1, 2...
# ZSH expects 1, 2, 3...
# We must add 1 to the Slurm ID.
ZSH_INDEX=$((SLURM_ARRAY_TASK_ID + 1))

CURRENT_SAMPLE_PATH=${SAMPLE_DIRS[$ZSH_INDEX]}

# Safety check
if [[ -z "$CURRENT_SAMPLE_PATH" ]]; then
    echo "Error: Zsh Array index $ZSH_INDEX returned no directory."
    exit 1
fi

SAMPLE_NAME=$(basename "$CURRENT_SAMPLE_PATH")
INPUT_FASTA="$CURRENT_SAMPLE_PATH/scaffolds.fasta"
BASE_OUT_DIR="$(pwd)/phabox_results_isolates"
SAMPLE_OUT_DIR="$BASE_OUT_DIR/$SAMPLE_NAME"

echo "=========================================="
echo "Slurm Task ID: $SLURM_ARRAY_TASK_ID"
echo "Zsh Array ID:  $ZSH_INDEX"
echo "Processing:    $SAMPLE_NAME"
echo "=========================================="

# 4. Execution
if [[ ! -f "$INPUT_FASTA" ]]; then
    echo "Error: scaffolds.fasta not found in $SAMPLE_NAME"
    exit 0
fi

mkdir -p "$SAMPLE_OUT_DIR"

phabox2 --task end_to_end \
        --contigs "$INPUT_FASTA" \
        --outpth "$SAMPLE_OUT_DIR" \
        --threads $SLURM_CPUS_PER_TASK --dbdir /sci/labs/morani/morani/icore-data/lab/Tools/phabox/phabox_db_v2_1

echo "Finished processing $SAMPLE_NAME"
