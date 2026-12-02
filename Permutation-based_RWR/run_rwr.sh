#!/bin/bash

#SBATCH --job-name=rwr_mut
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=10
#SBATCH --partition=long
#SBATCH --qos=users
#SBATCH --account=users
#SBATCH --time=144:0:0
#SBATCH --output=rwr_mut.txt

set -euo pipefail
which conda || true
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate re_gbm_170226

in="Preprocess/protein_filtered_data_mutations_mucount.txt"
seeddir="results/rwr/seeds"
outdir="results/rwr/tumor_networks"
outdir_noperm="results/rwr/tumor_networks_rwr_only"

mkdir -p "$seeddir" "$outdir" "$outdir_noperm"

awk -F'\t' '
NR>1 { print $1 > ("'"$seeddir"'/" $3 ".txt") }
' "$in"
for f in "$seeddir"/*.txt; do sort -u "$f" -o "$f"; done

interactome="data/hippie.graphml"

for f in "$seeddir"/*.txt; do
  python Permutation-based_RWR/rwr_user.py --interactome "$interactome" --initial_nodes "$f" --iteration 1000 --outdir "$outdir" --outdir_noperm "$outdir_noperm"
done

