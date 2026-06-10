# TIPU-DGP Build Status

Date: 2026-06-09

## Completed

### Data Conversion

Open Targets association parquet files were converted to normalized TSV:

- `data/processed/open_targets/25.09/gda_edges.tsv`
  - 3,987,332 edges
- `data/processed/open_targets/26.03/gda_edges.tsv`
  - 4,508,002 edges

Temporal edge statistics:

- train edges in `25.09`: 3,987,332
- future edges in `26.03`: 4,508,002
- overlapping edges: 3,740,560
- newly appearing future edges: 767,442
- train diseases: 22,778
- future diseases: 26,288
- train genes: 31,193
- future genes: 31,275

### Model v0/v0.1

Implemented:

- `scripts/tipu_dgp.py`
- `scripts/prepare_open_targets_edges.py`
- `scripts/evaluate_tipu_dgp.py`

Current TIPU-DGP v0:

- positive-unlabeled candidate sampling
- XGBoost lightweight ranker
- degree-only base features:
  - `disease_degree`
  - `gene_degree`
- HPO phenotype bridge features in v0.1:
  - `disease_hpo_count`
  - `gene_hpo_count`
  - `hpo_overlap_count`
  - `hpo_jaccard`

Diagnostic features still computed but excluded from the default model:

- `prev_score`
- `seen_in_train`

Reason: these features mostly teach the model to recover already-known pairs and are unsafe as main model features for future discovery.

### HPO Feature Bridge

Added:

- `data/raw/hgnc/hgnc_complete_set.txt`
- `data/processed/mappings/hgnc_ensembl_ncbi_gene_map.tsv`

The HGNC mapping bridges Open Targets Ensembl gene IDs to the NCBI Gene IDs used by HPO `genes_to_phenotype.txt`.

Coverage on Open Targets edges:

- `25.09` train edges:
  - disease-HPO edge coverage: 40.43%
  - gene-HPO edge coverage: 39.61%
  - both disease and gene HPO coverage: 16.65%
- `26.03` future edges:
  - disease-HPO edge coverage: 38.61%
  - gene-HPO edge coverage: 38.85%
  - both disease and gene HPO coverage: 15.91%

## Initial Runs

Sample setup:

- 20,000 sampled train positives
- 2 unlabeled candidates per positive
- 100,000 sampled future association pairs scored

Outputs:

- `results/predictions/tipu_dgp_v0/open_targets_25_09_to_26_03_sample.tsv`
- `results/predictions/tipu_dgp_v0/open_targets_25_09_to_26_03_sample_degree_only.tsv`
- `results/predictions/tipu_dgp_v0/open_targets_25_09_to_26_03_sample_hpo.tsv`
- `results/predictions/tipu_dgp_v0/eval_sample.tsv`
- `results/predictions/tipu_dgp_v0/eval_sample_degree_only.tsv`
- `results/predictions/tipu_dgp_v0/eval_sample_hpo.tsv`

Evaluation on the 100,000 sampled future associations:

| Model | New edges in sample | AUROC new-vs-other | AUPRC new-vs-other | Precision-new@10 | Precision-new@100 | Precision-new@1000 |
|---|---:|---:|---:|---:|---:|---:|
| Diagnostic with `prev_score`/`seen_in_train` | 17,139 | 0.4200 | 0.1507 | 0.000 | 0.000 | 0.061 |
| Degree-only TIPU-DGP v0 | 17,139 | 0.3719 | 0.1355 | 0.000 | 0.000 | 0.019 |
| HPO TIPU-DGP v0.1 | 17,139 | 0.3862 | 0.1374 | 0.000 | 0.080 | 0.075 |

Interpretation:

- The diagnostic model over-prioritizes already-known pairs.
- The degree-only model is cleaner but too weak.
- HPO phenotype overlap adds real top-k signal but is still far from a strong final model.
- The next useful contribution should combine HPO with GO/Reactome/STRING features and better candidate generation.

## Next Build Step

Implement feature modules in this order:

1. Cache HPO feature maps to avoid reparsing HPO/HGNC each run.
2. GOA/GO gene function counts and overlap.
3. Reactome pathway counts and overlap.
4. STRING PPI degree and disease-module proximity.
5. More realistic candidate generation for new-edge ranking:
   - new positives from `26.03 - 25.09`
   - degree-matched unlabeled candidates
   - disease-grouped ranking metrics

## Verification

Current test suite:

```text
python -m pytest tests
23 tests passed
```
