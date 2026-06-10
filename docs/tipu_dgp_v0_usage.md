# TIPU-DGP v0 Usage

Date: 2026-06-09

## What Exists

`scripts/tipu_dgp.py` implements a minimal, CPU-friendly TIPU-DGP v0:

- temporal edge split
- positive-unlabeled candidate sampling
- disease/gene degree features
- optional HPO disease-gene phenotype bridge features
- previous-release score feature
- XGBoost classifier used as a lightweight ranker
- prediction TSV output

This is intentionally small. GO/Reactome/STRING/MGI feature modules are the next implementation step.

## Current Feature Columns

```text
disease_degree
gene_degree
disease_hpo_count
gene_hpo_count
hpo_overlap_count
hpo_jaccard
```

`prev_score` and `seen_in_train` are still computed for diagnostics and baselines, but they are not used in the default TIPU-DGP model because they mostly teach the model to recover already-known pairs rather than future discoveries.

## Example Run

```bash
python scripts/tipu_dgp.py \
  --train-edges data/processed/gda_edges.example.tsv \
  --future-edges data/processed/gda_edges_future.example.tsv \
  --out results/predictions/tipu_dgp_v0/example_temporal.tsv \
  --unlabeled-per-positive 2 \
  --seed 13
```

Output schema:

```text
disease_id	gene_id	score	method_id	split
```

## Open Targets Conversion

Convert Open Targets association parquet directories into normalized TSV:

```bash
python scripts/prepare_open_targets_edges.py \
  --association-dir data/raw/open_targets/25.09/association_direct \
  --release 25.09 \
  --out data/processed/open_targets/25.09/gda_edges.tsv

python scripts/prepare_open_targets_edges.py \
  --association-dir data/raw/open_targets/26.03/association_direct \
  --release 26.03 \
  --out data/processed/open_targets/26.03/gda_edges.tsv
```

This requires `pyarrow` or `fastparquet` for parquet reading. The current environment has `pyarrow` installed and can read the parquet files.

## HPO Feature Inputs

TIPU-DGP v0.1 can use HPO disease/gene phenotype overlap:

```text
data/raw/hpo/phenotype.hpoa
data/raw/hpo/genes_to_phenotype.txt
data/raw/open_targets/25.09/disease/
data/processed/mappings/hgnc_ensembl_ncbi_gene_map.tsv
```

The gene map was generated from:

```text
data/raw/hgnc/hgnc_complete_set.txt
```

## Real Temporal Run

After converting parquet to TSV:

```bash
python scripts/tipu_dgp.py \
  --train-edges data/processed/open_targets/25.09/gda_edges.tsv \
  --future-edges data/processed/open_targets/26.03/gda_edges.tsv \
  --out results/predictions/tipu_dgp_v0/open_targets_25_09_to_26_03_sample_hpo.tsv \
  --unlabeled-per-positive 2 \
  --max-train-positives 20000 \
  --max-score-pairs 100000 \
  --seed 13 \
  --hpo-disease-annotations data/raw/hpo/phenotype.hpoa \
  --hpo-gene-annotations data/raw/hpo/genes_to_phenotype.txt \
  --disease-metadata-dir data/raw/open_targets/25.09/disease \
  --gene-id-map data/processed/mappings/hgnc_ensembl_ncbi_gene_map.tsv
```

Evaluate:

```bash
python scripts/evaluate_tipu_dgp.py \
  --predictions results/predictions/tipu_dgp_v0/open_targets_25_09_to_26_03_sample_hpo.tsv \
  --train-edges data/processed/open_targets/25.09/gda_edges.tsv \
  --future-edges data/processed/open_targets/26.03/gda_edges.tsv \
  --out results/predictions/tipu_dgp_v0/eval_sample_hpo.tsv \
  --k 10 100 1000
```

## Next Feature Modules

Implement in this order:

1. Cache HPO feature maps for faster repeated runs.
2. GOA/GO gene function counts and overlap.
3. Reactome pathway counts and overlap.
4. STRING degree and disease-module proximity.
5. PU reliable-unlabeled weighting beyond fixed weights.
