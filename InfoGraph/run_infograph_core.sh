#!/bin/bash

#SBATCH --job-name=core
#SBATCH --nodes=1
#SBATCH --mem=64G
#SBATCH --account=users
#SBATCH --qos=long
#SBATCH --partition=long
#SBATCH --time=96:0:0
#SBATCH --output=core_refine.txt

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate infograph_env

python --version
python -c "import torch; print(torch.__version__)"
python -c "import torch_geometric; print(torch_geometric.__version__)"

R=results/infograph

python InfoGraph/tune_infograph.py \
  --stage core

python InfoGraph/tune_infograph.py \
  --stage refine \
  --core-results "$R/tuning_results/core_results.tsv"

python InfoGraph/select_best.py \
  --results "$R/tuning_results/refine_results.tsv" \
  --output "$R/best_validation_model.tsv"

python InfoGraph/run_final_test.py \
  --best-model "$R/best_validation_model.tsv"
