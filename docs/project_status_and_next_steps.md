# Disease Gene Prediction Project Status and Next Steps

Date: 2026-06-10

## 1. Final Goal

The final goal is to build an AAAI-ready disease-gene prediction project with three connected contributions:

1. A realistic benchmark for disease-gene prediction.
2. A reproducible comparison against recent disease-gene prediction methods.
3. A lightweight method that can beat strong baselines without requiring heavy GPU resources.

The core research claim should not be based on random-split AUROC. Random splits are often too easy because they reward disease/gene popularity and can leak known biology. The project should instead focus on temporal and positive-unlabeled prediction:

> Given disease-gene associations known at an earlier Open Targets release, can a method rank disease-gene pairs that newly appear in a later release?

The current working method family is:

- `TIPU-DGP`: Temporal Inductive Positive-Unlabeled Disease-Gene Prediction.
- Later extension: `GenoTIP-DGP`, which adds GWAS/genetics priors after the base temporal benchmark is stable.

## 2. Current Benchmark Definition

Current benchmark version: `benchmark v1 corrected temporal discovery`.

Data snapshot:

- Train snapshot: Open Targets `25.09`
- Future snapshot: Open Targets `26.03`
- Train labels: direct target-disease associations in `25.09`
- Future labels: direct target-disease associations in `26.03`
- New future labels: pairs present in `26.03` but absent from `25.09`

Converted edge files:

- `data/processed/open_targets/25.09/gda_edges.tsv`
- `data/processed/open_targets/26.03/gda_edges.tsv`

Temporal statistics:

| Quantity | Count |
|---|---:|
| `25.09` train edges | 3,987,332 |
| `26.03` future edges | 4,508,002 |
| Overlapping edges | 3,740,560 |
| Newly appearing future edges | 767,442 |
| Train diseases | 22,778 |
| Future diseases | 26,288 |
| Train genes | 31,193 |
| Future genes | 31,275 |

Corrected sample evaluation:

- 20,000 sampled train positives for most lightweight runs.
- 20,000 sampled new `26.03 - 25.09` positives for scoring.
- 100,000 sampled disease-gene pairs that are still absent in `26.03`.
- 120,000 total score candidates in `data/processed/benchmarks/open_targets_25_09_to_26_03/candidates_new_vs_unseen_20k_u5.tsv`.
- All `25.09` known train edges are excluded from the score candidate pool.

Corrected evaluator:

- Prediction input schema: `disease_id`, `gene_id`, `score`, `method_id`, `split`
- Metrics:
  - AUROC new-vs-unseen
  - AUPRC new-vs-unseen
  - Precision-new@10
  - Precision-new@100
  - Precision-new@1000

Important interpretation:

- Positive label means "new in `26.03` compared with `25.09`".
- Negative/unlabeled label means "not known in `25.09` and still not present in `26.03`".
- Any pair already known in `25.09` is excluded before AUROC/AUPRC/top-k are computed.
- The previous `new-vs-other` evaluation is now considered obsolete because it treated old true associations as negatives.

## 3. Data Already Downloaded

The current local project has enough public data for benchmark v0 and first method development.

Main downloaded sources:

- Open Targets `25.09`
  - `association_direct`
  - `disease`
  - `target`
- Open Targets `26.03`
  - `association_direct`
  - `disease`
  - `target`
- HPO
  - `hp.obo`
  - `phenotype.hpoa`
  - `genes_to_phenotype.txt`
- HGNC
  - `hgnc_complete_set.txt`
- MGI
  - `MGI_GenePheno.rpt`
  - `MGI_Geno_DiseaseDO.rpt`
- GO / GOA
  - `go.obo`
  - `goa_human.gaf.gz`
- Reactome
  - `UniProt2Reactome_All_Levels.txt`
- STRING
  - `9606.protein.physical.links.v12.0.txt.gz`

Derived mapping:

- `data/processed/mappings/hgnc_ensembl_ncbi_gene_map.tsv`

This maps Open Targets Ensembl gene IDs to NCBI Gene IDs, which are needed for HPO gene phenotype annotations.

## 4. What Has Been Built

### 4.1 Core Scripts

Implemented:

- `scripts/prepare_open_targets_edges.py`
  - Converts Open Targets association parquet files into normalized disease-gene TSV files.
- `scripts/tipu_dgp.py`
  - Builds temporal split.
  - Samples positive-unlabeled training pairs.
  - Builds features.
  - Trains a CPU-friendly XGBoost ranker.
  - Outputs prediction TSV.
- `scripts/evaluate_tipu_dgp.py`
  - Applies unified temporal evaluator to any prediction TSV.
  - Excludes all train-snapshot known pairs before computing metrics.
- `scripts/make_temporal_candidates.py`
  - Builds leakage-safe `new-vs-unseen` candidate pools.
- `scripts/prepare_migcn_benchmark.py`
  - Converts the Open Targets temporal sample into MiGCN's `train.txt`, `test.txt`, `item_graph.txt`, and `user_graph.txt` format.
  - Supports external score candidate TSVs so MiGCN uses the same benchmark pool as TIPU-DGP.

### 4.2 TIPU-DGP Feature Blocks

Current base features:

- `disease_degree`
- `gene_degree`

Diagnostic features computed but excluded from the default model:

- `prev_score`
- `seen_in_train`

Reason for exclusion:

- These features mainly teach the model to recover already-known associations.
- They are unsafe as main future-discovery features.

HPO phenotype bridge features:

- `disease_hpo_count`
- `gene_hpo_count`
- `hpo_overlap_count`
- `hpo_jaccard`

GO profile features were implemented as an ablation:

- `disease_go_count`
- `gene_go_count`
- `go_overlap_count`
- `go_jaccard`

However, the current GO profile version did not improve the model.

### 4.3 Tests

Current test command:

```bash
python -m pytest tests
```

Current result:

```text
31 passed
```

## 5. Current Results

Corrected leaderboard:

| Model | Split | AUROC | AUPRC | P@100 | P@1000 | Notes |
|---|---|---:|---:|---:|---:|---|
| Popularity gene degree | temporal new-vs-unseen 20k/u5 | 0.822339 | 0.441399 | 0.730 | 0.653 | Strongest current baseline by global AUROC/AUPRC. |
| TIPU-DGP degree-only | temporal new-vs-unseen 20k/u5 | 0.717136 | 0.359349 | 0.720 | 0.641 | Popularity/degree is a strong fair baseline after old edges are excluded. |
| TIPU-DGP HPO/u5 | temporal new-vs-unseen 20k/u5 | 0.737688 | 0.379827 | 0.850 | 0.671 | Current best lightweight TIPU result. |
| MiGCN adapted, 3 epochs | temporal new-vs-unseen 20k/u5 | 0.488461 | 0.161949 | 0.180 | 0.155 | Corrected external baseline using the same candidate pool. |
| MiGCN adapted, 100 epochs | temporal new-vs-unseen 20k/u5 | 0.638795 | 0.222904 | 0.090 | 0.073 | Longer CPU run improves AUROC over 3 epochs but still trails popularity and TIPU-HPO. |

Disease-level ranking metrics are reported separately because they answer a different question from global pair-level AUROC/AUPRC:

| Model | Disease mean AUROC | MRR | HR@1 | HR@10 | MAP |
|---|---:|---:|---:|---:|---:|
| Popularity gene degree | 0.836473 | 0.720920 | 0.548411 | 0.998522 | 0.647819 |
| TIPU-DGP HPO/u5 | 0.759332 | 0.689924 | 0.513673 | 0.997290 | 0.591551 |
| MiGCN adapted, 3 epochs | 0.487460 | 0.379397 | 0.163833 | 0.946785 | 0.326845 |
| MiGCN adapted, 100 epochs | 0.652169 | 0.540659 | 0.323725 | 0.976842 | 0.470876 |

Current best external baseline:

- `MiGCN adapted, 100 epochs` on corrected `new-vs-unseen` candidates.

Current strongest simple baseline:

- `Popularity gene degree`

Current best TIPU-DGP setting:

- `TIPU-DGP HPO/u5`

Main performance target on the corrected candidate pool:

| Target Metric | Need To Beat |
|---|---:|
| AUROC | 0.822339 |
| AUPRC | 0.441399 |
| P@1000 | 0.671 |

TIPU-DGP HPO/u5 currently beats MiGCN, but not the popularity baseline on AUROC/AUPRC:

| Method | AUROC | AUPRC | P@100 | P@1000 |
|---|---:|---:|---:|---:|
| Popularity gene degree | 0.822339 | 0.441399 | 0.730 | 0.653 |
| TIPU-DGP HPO/u5 | 0.737688 | 0.379827 | 0.850 | 0.671 |
| MiGCN adapted, 100 epochs | 0.638795 | 0.222904 | 0.090 | 0.073 |

The previous `temporal_sample_new_vs_other` leaderboard is obsolete. It is useful only as a diagnostic showing why old known associations must be excluded.

## 6. External Method Reproduction Status

### MiGCN Native Reproduction

MiGCN was first reproduced on its native OMIM cross1 split.

Result after 5 CPU epochs:

| Metric | Value |
|---|---:|
| AUC | 0.76288 |
| Precision@1 | 0.02904 |
| Precision@5 | 0.01674 |
| Precision@10 | 0.01204 |
| Recall@1 | 0.02662 |
| Recall@5 | 0.07750 |
| Recall@10 | 0.11095 |

This result is useful for checking that the code runs, but it is not directly comparable to our Open Targets benchmark.

### MiGCN Adapted To Our Corrected Benchmark

MiGCN was adapted to the Open Targets temporal sample, then re-run after the benchmark fix.

Adaptation details:

- `train.txt`: disease-to-gene interactions from sampled `25.09` train edges.
- `test.txt`: disease-to-gene score pairs from corrected `new-vs-unseen` candidates.
- `item_graph.txt`: gene-gene projection from train-only disease-gene graph.
- `user_graph.txt`: disease-disease projection from train-only disease-gene graph.
- No future `26.03` information is used to build train graphs.
- MiGCN was modified to output benchmark prediction TSV using the same score pairs.

Corrected adapted dataset:

| Quantity | Count |
|---|---:|
| Train edges | 20,000 |
| Score pairs | 120,000 |
| Diseases | 7,892 |
| Genes | 30,735 |

Corrected MiGCN results:

| Metric | 3 epochs | 100 epochs |
|---|---:|---:|
| AUROC | 0.488461 | 0.638795 |
| AUPRC | 0.161949 | 0.222904 |
| P@1000 | 0.155 | 0.073 |
| Disease mean AUROC | 0.487460 | 0.652169 |
| MRR | 0.379397 | 0.540659 |
| HR@1 | 0.163833 | 0.323725 |
| HR@10 | 0.946785 | 0.976842 |
| MAP | 0.326845 | 0.470876 |

This gives the project a corrected external baseline to beat.

## 7. Key Scientific Interpretation So Far

### 7.1 The Corrected Benchmark Is Working

The corrected benchmark is useful because it asks the right question:

> Among pairs not known at `25.09`, which ones will appear in `26.03`?

Observed behavior:

- Degree-only/popularity is a strong fair baseline: AUROC 0.717136.
- Gene-degree popularity is even stronger: global AUROC 0.822339 and disease mean AUROC 0.836473.
- HPO improves over TIPU degree-only in P@1000, but does not beat gene-degree popularity in AUROC/AUPRC/MRR/MAP.
- MiGCN 100-epoch CPU reproduction improves over 3 epochs, but remains weaker than popularity and TIPU-HPO on this candidate pool.
- The benchmark is not saturated, but it now shows real signal rather than an artifact.

### 7.2 The Old Benchmark Was Structurally Wrong

The old evaluator asked:

> Among future `26.03` associations, which ones are newly appearing rather than already known?

That made old, true, well-studied disease-gene associations count as negatives. A good DGP model naturally ranks those high, so AUROC below 0.5 was not evidence of reverse biological signal. It was evidence that the evaluation target was wrong.

This has now been fixed by excluding all `25.09` known pairs before evaluation.

### 7.3 MiGCN Is A Real Target

MiGCN adapted gives a stronger graph-based baseline. It is not huge, and it can run on CPU in reduced settings, so reviewers may reasonably expect comparison against it or a similar graph baseline.

For the project to be competitive, TIPU-DGP/GenoTIP-DGP should beat MiGCN adapted on the corrected temporal benchmark, especially on:

- AUROC
- P@1000

TIPU-DGP HPO/u5 beats the current 100-epoch CPU MiGCN baseline on AUROC, AUPRC, and P@1000. However, gene-degree popularity is now the primary baseline to beat for AUROC/AUPRC and disease-level MRR/MAP.

## 8. Current Problems

### Problem 1: Old Evaluation Target Was Wrong

Status: fixed for the current sample benchmark.

The old `new-vs-other` setup treated old true associations as negatives. This made AUROC hard to interpret and sometimes inverted good DGP behavior.

Corrected setup:

- Candidate pool excludes all `25.09` known pairs.
- Positives are `26.03 - 25.09` newly appearing pairs.
- Negatives/unlabeled are pairs still absent in `26.03`.
- AUROC/AUPRC now have meaningful >0.5 interpretation.

### Problem 2: GO Feature Is Too Crude

The GO profile feature used a disease profile built from all known training genes. This probably over-represents broad biological processes and well-studied genes.

Observed result:

- HPO-only P@1000: 0.075
- HPO+GO P@1000: 0.034

Therefore, GO should not be used in this crude form as a main feature.

### Problem 3: Popularity Is The Main Baseline To Beat

TIPU-DGP HPO/u5 already beats the current MiGCN 100-epoch CPU baseline. This is encouraging, but the paper cannot claim a strong method until it beats or controls for gene popularity:

- MiGCN with more epochs and 3 seeds.
- Direct train-only SVD and graph propagation baselines on the corrected candidate pool.
- Degree/popularity baseline must be reported because it is strong and fair.
- Low-degree and cold-disease slices, where popularity should be less dominant.

The method contribution should focus on beating strong popularity/graph baselines or showing clear gains in low-degree/cold-disease settings where popularity is less biologically satisfying.

### Problem 4: Current Sample Benchmark Is Not Yet Full Paper Benchmark

The sample benchmark is useful for development, but the paper will need:

- Full or larger temporal candidate evaluation.
- Disease-grouped ranking.
- Cold disease split.
- Low-degree disease bucket.
- More external baselines.

## 9. Next Steps

### Step 1: Make Corrected Benchmark Reviewer-Proof

Build a temporal validation split inside `25.09` or across earlier releases if available.

Preferred route:

1. Add Open Targets `24.09` or `24.06` if available.
2. Train on earlier snapshot.
3. Validate on newly appearing edges in `25.09`.
4. Tune model and sampling using temporal-new labels.
5. Test once on `26.03`.

If earlier snapshots are not immediately available, create a pseudo-temporal setup inside `25.09` using association score/evidence confidence carefully, but this is weaker.

### Step 2: Re-evaluate Graph Embedding Features On Corrected Candidates

Implemented so far:

- hand-built graph projection features
- resource-allocation baseline
- train-only matrix SVD baseline

Next graph improvements:

- tune matrix SVD components and score normalization
- try weighted SVD using Open Targets `25.09` association score
- add disease-level rank calibration for SVD scores
- try personalized PageRank / random walk from known disease genes
- use graph score as a primary ranker and HPO as a reranker, not a naive linear mixture

These features should be built only from `25.09` train edges.

Success criterion:

- Beat TIPU-DGP HPO/u5 P@1000 = 0.671 on corrected 20k/u5 candidates, or improve AUROC/AUPRC without hurting top-k.
- Beat gene-degree popularity AUROC = 0.822339 and AUPRC = 0.441399, or show wins in low-degree/cold-disease slices.

### Step 3: Improve Positive-Unlabeled Sampling

Current sampling uses random unlabeled genes for each disease.

Improve by adding:

- degree-matched unlabeled sampling
- hard unlabeled sampling from graph-near genes
- reliable-negative filtering
- training disease-level ranking objective instead of only binary classification

Success criterion:

- Preserve TIPU-DGP HPO/u5 P@100 >= 0.850 on corrected 20k/u5 candidates.
- Improve AUPRC above 0.379827.

### Step 4: Rebuild GO/Reactome Features More Carefully

Do not use broad unweighted GO overlap as a main feature.

Instead try:

- information-content-weighted GO overlap
- only experimental GO evidence
- GO term depth filtering
- Reactome pathway overlap as a narrower functional feature

Use ablations to ensure each feature helps.

### Step 5: Add GWAS/Genetics Prior Later

GWAS should not be the immediate next step until the temporal benchmark and graph baselines are stable.

When added, use:

- Open Targets genetics/L2G-derived disease-gene evidence where timestamp-safe
- MAGMA/PoPS only for selected diseases with public summary statistics

Main risk:

- Genetics evidence can overlap with Open Targets labels, so leakage controls are required.

### Step 6: Expand Benchmark For Paper

After beating MiGCN on the sample benchmark, extend to:

- larger temporal score set
- full temporal candidate ranking
- disease-grouped metrics
- low-degree disease slice
- cold disease split
- multiple Open Targets release transitions

## 10. Immediate Action Plan

The next coding target should be:

> Add corrected benchmark baselines and test whether graph/PU changes beat the strong TIPU HPO and degree baselines.

Concrete implementation order:

1. Implement a fast bipartite resource-allocation score:
   - disease `d`
   - candidate gene `g`
   - shared diseases/genes through the `25.09` train graph
2. Add personalized PageRank or random-walk score from each disease's known genes.
3. Cache graph features for the 120k corrected score pairs.
4. Train TIPU-DGP with HPO/u5 + graph features.
5. Evaluate on the same `120k` corrected temporal candidate pool.

Target result:

| Metric | Minimum Goal |
|---|---:|
| AUROC | > 0.822339 |
| AUPRC | > 0.441399 |
| P@1000 | > 0.671 |
| P@100 | >= 0.850 |

If this succeeds, the project has a credible path:

- Benchmark contribution: realistic temporal/PU disease-gene prediction.
- Method contribution: lightweight phenotype + graph + PU ranker.
- Comparison contribution: beats adapted MiGCN under the same Open Targets temporal benchmark with much lower complexity.

## 11. Files To Know

Core docs:

- `docs/disease_gene_predict_aaai_roadmap.md`
- `docs/benchmark_spec.md`
- `docs/genotip_dgp_model_design.md`
- `docs/tipu_dgp_build_status.md`
- `docs/method_reproduction_playbook.md`

Core scripts:

- `scripts/prepare_open_targets_edges.py`
- `scripts/make_temporal_candidates.py`
- `scripts/tipu_dgp.py`
- `scripts/evaluate_tipu_dgp.py`
- `scripts/prepare_migcn_benchmark.py`

Results:

- `results/leaderboard.tsv`
- `results/leaderboard_temporal_new_vs_unseen_20k_u5.tsv`
- `results/runs.tsv`
- `results/external_method_reproductions.tsv`
- `results/predictions/tipu_dgp_v0/`
- `results/predictions/migcn/`

External methods:

- `external/methods/MiGCN/`
- `external/method_repos.tsv`

## 12. Bottom Line

The project is now past the "setup" stage.

What is done:

- Data downloaded.
- Open Targets corrected temporal `new-vs-unseen` benchmark built.
- TIPU-DGP v0/v0.1 implemented.
- HPO feature bridge implemented.
- GO ablation tested.
- MiGCN reproduced and adapted to the corrected benchmark, including a 100-epoch CPU run.
- Gene-degree popularity baseline added and is currently the strongest AUROC/AUPRC baseline.
- TIPU-DGP HPO/u5 beats MiGCN 100 epoch and slightly beats popularity on global P@1000, but not on AUROC/AUPRC.

What remains:

- Add multi-seed MiGCN runs and graph/SVD popularity-aware baselines.
- Improve TIPU-DGP beyond gene-degree popularity or demonstrate robust low-degree/cold-disease wins.
- Make the benchmark larger and more reviewer-proof with disease-grouped and cold/low-degree slices.
- Add GWAS/genetics priors only after leakage-safe benchmark logic is stable.
