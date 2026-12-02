#!/bin/bash

#SBATCH --job-name=clustering
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --account=users
#SBATCH --qos=long
#SBATCH --partition=long
#SBATCH --time=168:0:0
#SBATCH --output=clustering.txt

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate clustering

E=results/infograph/final_test
C=results/clustering

python Clustering-Pareto/low_dimension_cluster_pipeline.py \
  --ids_path "$E/original_ids.npy" \
  --emb_path "$E/original_embeddings.npy" \
  --survival_data data/gbm_tcga_pan_can_atlas_2018/data_clinical_patient.txt \
  --config Clustering-Pareto/pipeline_runs.json \
  --min_n_cluster 3 \
  --max_n_cluster 30 \
  --perturbation_percent 0.15 \
  --perturbation_iteration 50 \
  --max_workers 32 \
  --output_dir "$C"

python Clustering-Pareto/cluster_quality_calculation.py \
  --cvi_path "$C/cvi.csv" \
  --cluster_folder_path "$C/cluster"

python Clustering-Pareto/kcore_concordance.py
python Clustering-Pareto/network_separation_gap.py
python Clustering-Pareto/pareto_4met.py
