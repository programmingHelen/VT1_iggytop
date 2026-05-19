#!/bin/bash
#SBATCH --job-name=tcr_gnn
#SBATCH --output=/cluster/home/martihe1/log/%j_%N__tcr_gnn.out
#SBATCH --error=/cluster/home/martihe1/log/%j_%N__tcr_gnn.err
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --partition=gpu_top
#SBATCH --account=cai_exp

# ── paths ─────────────────────────────────────────────────────────────────────
# Your cluster project root is your home directory where 'codes', 'data', etc. live
PROJECT=/cluster/home/martihe1
LOG_DIR=$PROJECT/log
OUT_DIR=$PROJECT/outputs/gnn_models

# Change this path to match your environment folder name (e.g., venv or venv_fresko)
VENV_PATH=$PROJECT/venv

echo "Job ID  : $SLURM_JOB_ID"
echo "Node    : $(hostname)"
echo "Time    : $(date)"
echo "Project : $PROJECT"

# ── environment ───────────────────────────────────────────────────────────────
# Explicitly activate your virtual environment (Avoid loading system python modules)
source $VENV_PATH/bin/activate

# Define an explicit pointer to the environment's python execution binary
PYTHON_EXEC=$VENV_PATH/bin/python

# Install package in editable mode if not already installed
$PYTHON_EXEC -c "import codes.gnn.models" 2>/dev/null || {
    echo "Installing iggytop package ..."
    $PYTHON_EXEC -m pip install -q -e $PROJECT
}

# Install torch_geometric if missing
$PYTHON_EXEC -c "import torch_geometric" 2>/dev/null || {
    echo "Installing torch_geometric ..."
    $PYTHON_EXEC -m pip install -q torch_geometric
    $PYTHON_EXEC -m pip install -q torch_scatter torch_sparse \
        -f https://data.pyg.org/whl/torch-$($PYTHON_EXEC -c "import torch; print(torch.__version__)").html
}

$PYTHON_EXEC -c "import yaml"    2>/dev/null || $PYTHON_EXEC -m pip install -q pyyaml
$PYTHON_EXEC -c "import sklearn" 2>/dev/null || $PYTHON_EXEC -m pip install -q scikit-learn
$PYTHON_EXEC -c "import mlflow"  2>/dev/null || $PYTHON_EXEC -m pip install -q mlflow

# ── args ──────────────────────────────────────────────────────────────────────
CONFIG_NAME=${1:-sage_bilinear}
MODE=${2:-train}
OVERRIDES=${@:3} 

# Fixed: Removed the redundant /codes/ folder duplicate
CONFIG=$PROJECT/codes/gnn/configs/${CONFIG_NAME}.yaml

echo "Config  : $CONFIG"
echo "Mode    : $MODE"
echo "Overrides: $OVERRIDES"

# ── setup output dirs ─────────────────────────────────────────────────────────
mkdir -p $LOG_DIR $OUT_DIR

cd $PROJECT

# ── smoke test ────────────────────────────────────────────────────────────────
echo ""
echo "=== Smoke test (one_batch) ==="
$PYTHON_EXEC -u -m codes.gnn.train \
    --config $CONFIG \
    --mode one_batch \
    --no-mlflow \
    $OVERRIDES

if [ $? -ne 0 ]; then
    echo "Smoke test FAILED — aborting job."
    exit 1
fi

echo "Smoke test passed."

# skip full training if mode was one_batch
if [ "$MODE" = "one_batch" ]; then
    echo "Mode is one_batch — skipping full training."
    echo "Done at $(date)"
    exit 0
fi

# ── full training ─────────────────────────────────────────────────────────────
echo ""
echo "=== Full training ==="
$PYTHON_EXEC -u -m codes.gnn.train \
    --config $CONFIG \
    --mode $MODE \
    $OVERRIDES

echo ""
echo "Done at $(date)"

# ── submit examples ───────────────────────────────────────────────────────────
# Default SAGE + bilinear, full training:
#   sbatch codes/gnn/submit_gnn.slurm
#
# GAT variant:
#   sbatch codes/gnn/submit_gnn.slurm gat_bilinear
#
# Quick 5-epoch test (no GPU queue wait):
#   sbatch codes/gnn/submit_gnn.slurm sage_bilinear train training.epochs=5
#
# Smoke test only:
#   sbatch codes/gnn/submit_gnn.slurm sage_bilinear one_batch
#
# Check logs:
#   tail -f log/<job_id>_*_tcr_gnn.out
