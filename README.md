The pipeline:

1. builds one network per tumor from its somatic mutations, using random walk with restart (RWR) and a degree-preserving null model;
2. embeds each network as a whole graph with InfoGraph;
3. selects a clustering solution by multi-objective Pareto optimisation.

This repository covers steps from the raw TCGA mutation file to the final cluster assignment, plus the cluster k-cores and the drug-proximity code. 

## Repository layout

```
Preprocess/                      mutation filtering, HIPPIE preprocessing
Permutation-based_RWR/           tumor-specific network reconstruction
InfoGraph/                       graph-level embeddings, tuning, evaluation
Clustering-Pareto/               dimensionality reduction + clustering grid, metrics, Pareto selection, cluster k-cores
Proximity-Complementary_Exposure/ drug proximity and complementary exposure

```

## Inputs

`data_mutations.txt` | cBioPortal, study `gbm_tcga_pan_can_atlas_2018` (https://www.cbioportal.org/study/summary?id=gbm_tcga_pan_can_atlas_2018)
`hippie.graphml` |  Built with `Preprocess/preprocess_hippie.ipynb` from HIPPIE v2.3 

## Filtered mutation file

The filtered data mutation file 'protein_filtered_data_mutations_mucount.txt' is derived from 'data_mutations.txt' of the cBioPortal. In the raw data, columns 1, 2, 17 and 9 contains `Hugo_Symbol`, `Entrez_Gene_Id`, `Tumor_Sample_Barcode`, `Consequence`, respectively. A gene mutated more than once in a tumor appears in several rows; `run_rwr.sh` collapses these into unique seed genes.


## External tools

- `setup_infograph.sh` fetches [InfoGraph](https://github.com/sunfanyunn/InfoGraph) (Sun et al., ICLR 2020), commit `7143502`. It places `gin.py`, `losses.py`, `model.py` and `cortex_DIM/` in `InfoGraph/`, and removes the hard-coded `.cuda()` calls in `losses.py` so training runs on CPU.
- `setup_toolbox.sh` fetches [toolbox](https://github.com/emreg00/toolbox) (Guney et al., 2016), commit `b662ce6`, into `Proximity-Complementary_Exposure/toolbox/`.


## Pipeline

| Step | Command | Main output |
| --- | --- | --- |
| 1 | `bash Preprocess/filter_mut.sh` | `Preprocess/protein_filtered_data_mutations_mucount.txt` |
| 2 | `Preprocess/preprocess_hippie.ipynb` | `data/hippie.graphml` |
| 3 | `sbatch Permutation-based_RWR/run_rwr.sh` | `results/rwr/tumor_networks/` |
| 4 | `python InfoGraph/create_benchmark_and_split.py` | `results/infograph/{perturbed_networks,validation_split,test_split}/` |
| 5 | `sbatch InfoGraph/run_infograph_core.sh` | `results/infograph/final_test/original_embeddings.npy` |
| 6 | `sbatch Clustering-Pareto/run_clustering.sh` | `results/clustering/pareto_4metrics_minmax/best_solution_minmax.csv` |
| 7 | `python Clustering-Pareto/create_min2_kcore_4met.py` | `results/kcore/` |
| 8 | `run_cluster_proximity.sh <cluster>`, then `comp_exp.py` | `results/network_prox/` |

### Step 1: Filter mutations

`Preprocess/filter_mut.sh` reads `data/gbm_tcga_pan_can_atlas_2018/data_mutations.txt` and:

- keeps variants whose VEP consequence is protein-altering: `missense_variant`, `frameshift_variant`, `inframe_insertion`, `inframe_deletion`, `stop_gained`, `stop_lost`, `start_lost`, `splice_acceptor_variant`, `splice_donor_variant`, `transcript_ablation`, `protein_altering_variant`;
- keeps primary tumor samples only (barcode ending in `-01`);
- keeps samples with at least 20 and fewer than 500 such mutation records.

### Step 2: Prepare the HIPPIE interactome

`Preprocess/preprocess_hippie.ipynb` is written for Google Colab. It downloads HIPPIE v2.3 (`HIPPIE-2.3.mitab.txt`), removes self-loops and duplicate interactions, and writes several ID and confidence variants. The study uses the HGNC-symbol network with all confidence values (`hippie_interactome_hgnc_all.graphml`), which the last cell renames to `hippie.graphml`.


### Step 3: Tumor-specific networks (permutation-based RWR)

`Permutation-based_RWR/run_rwr.sh` writes one seed-gene list per tumor to `results/rwr/seeds/`. It then runs `rwr_user.py` on each tumor, which:

1. runs RWR on HIPPIE 
2. repeats RWR on 1,000 degree-preserving rewired interactomes, each made with |E| edge swaps 
3. keeps nodes whose real RWR score is higher than their rewired score in at least 990 of 1,000 rewirings
4. takes the largest connected component of those nodes, adds back the tumor's seed genes, and saves the induced subgraph of HIPPIE.

Outputs:

- `results/rwr/tumor_networks/<barcode>.json`: the permutation-filtered tumor-specific networks, used everywhere downstream;
- `results/rwr/tumor_networks_rwr_only/<barcode>_noperm.json`: RWR-only networks of the same size, for the comparison in Fig. 2.

Each JSON holds `nodes` (`id`, `is_initial` = `"initial node"` for mutated seed genes, `"non-initial node"` otherwise) and `edges` (pairs of gene symbols).


### Step 4: Perturbed networks for InfoGraph evaluation

`InfoGraph/create_benchmark_and_split.py` makes 100 copies of every tumor network with 10% of edges removed at random. It splits them per tumor into 30 validation and 70 test copies:

- `results/infograph/perturbed_networks/`
- `results/infograph/validation_split/`
- `results/infograph/test_split/`

### Step 5: InfoGraph tuning, selection and test

`InfoGraph/run_infograph_core.sh` runs four scripts in order:

1. `tune_infograph.py --stage core`: grid over hidden dimension (16, 32, 64), GIN layers (2–5) and learning rate (1e-4, 5e-4, 1e-3, 5e-3), evaluated at epochs 25, 50, 100, 200, 300 and 500;
2. `tune_infograph.py --stage refine`: grid over node-identity dimension (16, 32, 64), batch size (32, 64, 128) and prior (off, or on with γ = 0.01, 0.1, 1.0), using the best core setting;
3. `select_best.py`: ranks by top-1, then MRR, then cosine gap;
4. `run_final_test.py`: evaluates the selected checkpoint on the test split and saves the embeddings of the original networks.

Node features are a 64-d fixed random vector per protein plus a binary mutated-seed flag (`InfoGraph/custom_loader.py`). The selected model uses 2 GIN layers, 64 hidden units, a 64-d node-identity vector, learning rate 0.005, batch size 64, 100 epochs and no prior. Each graph embedding is 2 × 64 = 128-d.

Outputs in `results/infograph/`:

- `tuning_results/core_results.tsv`, `tuning_results/refine_results.tsv`: validation metrics of every configuration and epoch;
- `best_validation_model.tsv`: the selected configuration and checkpoint path;
- `final_test/final_test_metrics.tsv`: test-set top-1, MRR and cosine gap;
- `final_test/original_embeddings.npy` (373 × 128) and `final_test/original_ids.npy` (tumor barcodes in the same order): the input to clustering.

### Step 6: Clustering grid and Pareto selection

`Clustering-Pareto/run_clustering.sh` runs:

1. **`low_dimension_cluster_pipeline.py`.** It reads the configuration grid `Clustering-Pareto/pipeline_runs.json`: 340 reducer settings (40 t-SNE, 300 UMAP) × 1,505 clusterer settings (5 affinity propagation, 1,500 HDBSCAN) = 511,700 combinations.
    - Solutions with fewer than 3 or more than 30 clusters, or at least 20% noise, are dropped.
    - For the rest, stability is computed: median ARI over 50 re-clusterings with 15% of tumors removed.
    - It writes `results/clustering/cvi.csv`, one label file per solution in `results/clustering/cluster/<job_id>.csv`, `results/clustering/job_manifest.csv`, and the low-dimensional embeddings in `results/clustering/emb/`.
2. **`cluster_quality_calculation.py`.** Computes normalised cluster-size entropy and groups solutions with identical scores, writing `cluster_quality_scores.csv` and `job_groups.csv`.
3. **`kcore_concordance.py`.** Computes k-core concordance for each group (`kcore_concordance_by_group.csv`).
4. **`network_separation_gap.py`.** Computes the network similarity gap, i.e. mean within-cluster minus between-cluster Jaccard similarity of tumor networks (`network_overlap_separation_by_group.csv`).
5. **`pareto_4met.py`.** Finds the Pareto front over stability, size balance, k-core concordance and similarity gap. It picks the front solution closest to the ideal point (1, 1, 1, 1) after min–max scaling, and writes `results/clustering/pareto_4metrics_minmax/` (`best_solution_minmax.csv`, `pareto_front_minmax.csv`, `all_solutions_with_pareto.csv`).

### Selected cluster assignment

`Clustering-Pareto/de5772783b13833dffbd9e14d23d0029d5b3d8b4.csv` is the solution selected in the paper. It has two columns:

`tumor_id` | TCGA sample barcode (373 primary tumors) 
`labels` | Cluster label, 0–16 (17 clusters, no noise). The paper numbers clusters 1–17. 

The file name is the solution's `job_id`. The clustering pipeline names every solution this way: a SHA-1 hash of its reducer and clusterer parameters. The same ID appears in `best_solution_minmax.csv`, and a re-run writes this solution to `results/clustering/cluster/de5772783b13833dffbd9e14d23d0029d5b3d8b4.csv`.

This ID corresponds to:

- UMAP: `n_neighbors=100`, `init='pca'`, `min_dist=0.4`, `local_connectivity=30`, `random_state=123`;
- affinity propagation: `damping=0.7`, `max_iter=10000`, `convergence_iter=60`, `random_state=42`.

### Step 7: Cluster k-core networks

'Clustering-Pareto/create_min2_kcore_4met.py'

For each cluster in the selected assignment, this:

1. merges the cluster's tumor networks;
2. keeps nodes present in at least two tumors;
3. extracts the k-core at the third quartile of node coreness.

Output goes to `results/kcore/cluster_aggregated_networks_min2tumors/kcore_results/` (`cluster_<c>_maxcore_k<k>_nodes.csv` and `_edges.csv`, plus `kcore_summary.csv`).

### Step 8: Drug proximity and complementary exposure

```bash
for c in $(seq 0 16); do bash Proximity-Complementary_Exposure/run_cluster_proximity.sh $c; done
conda activate clustering
python Proximity-Complementary_Exposure/comp_exp.py
```

- `prox_all.py` (Python 2.7, uses `toolbox`) computes network proximity z-scores between each cluster k-core and every drug in `approved_BBB_drug_targets_symbols.csv`: 1,000 degree-matched random sets, minimum bin size 100. It writes `results/network_prox/cluster<c>_BBB_proximity.csv`.
- `comp_exp.py` pairs proximal (z < −2) nervous-system drugs (`final_N_drugs.csv`) with antineoplastic inhibitors (`final_O_inhibitor_drugs.csv`). It computes their network separation and writes `results/network_prox/drug_pair_separation_hippie/`. Pairs with separation ≥ 0 meet the complementary exposure criterion.

The drug tables contain approved drugs (OpenTargets) filtered for blood–brain barrier permeability (B3DB):

- 206 nervous-system drugs (ATC N);
- 13 antineoplastic inhibitors (OncoTargets);
- 589 drugs in total in the proximity table.

## Citation

If you use this code, please cite Duran, I. I., Hatipoglu, L., & Tuncbag, N. (2026). Graph-Level Embedding of Tumor-Specific Networks Groups Mutationally Diverse Tumors. bioRxiv [Preprint].
