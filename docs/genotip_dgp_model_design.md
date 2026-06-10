# GenoTIP-DGP Model Design

Date: 2026-06-08

## Positioning

Working name: `GenoTIP-DGP`

Full name: Genetics-informed Temporal Inductive Positive-Unlabeled Disease-Gene Prediction.

Paper positioning:

> We build a realistic temporal benchmark for disease-gene prediction and introduce a lightweight genetics-informed PU ranker that integrates GWAS-derived gene evidence with phenotype, pathway, and network features.

This is not only a benchmark paper and not only a new model paper. The intended contribution is:

1. A temporal/inductive/PU benchmark for realistic disease-gene discovery.
2. A diagnosis of why existing DGP methods overperform under random splits.
3. A genetics-informed reference model that uses GWAS evidence to predict future disease-gene associations.

## Motivation

Most existing DGP methods start from known biomedical knowledge:

- known disease-gene associations
- PPI networks
- GO/HPO annotations
- disease similarity
- KG completion
- disease text or protein sequence embeddings

This creates three risks:

1. **Known-knowledge reinforcement**: models recover what is already densely annotated.
2. **Popularity bias**: high-degree genes and well-studied diseases dominate predictions.
3. **Weak future-discovery validity**: random held-out edges do not prove the model can predict future discoveries.

GWAS evidence can help because it comes from human population genetic association signals. It is still imperfect, but it gives an orthogonal disease-to-locus-to-gene signal that is not merely propagation from known GDA labels.

## Core Research Question

Can GWAS-derived genetics evidence improve temporal, inductive, positive-unlabeled disease-gene prediction under realistic benchmark settings, especially for future associations and low-degree diseases?

## Data Design

### Core Label Snapshots

Use Open Targets direct target-disease associations:

- `25.09`: training/previous snapshot
- `26.03`: future/latest snapshot

Benchmark v0:

- Train positives: disease-gene pairs present in `25.09`
- Temporal test positives: disease-gene pairs newly appearing in `26.03` but absent in `25.09`
- Candidate set: all valid target genes after filtering
- Unknown pairs: unlabeled, not true negatives

Later expansion:

- Add `23.09` and `24.09` to build multi-window temporal evaluation:
  - `23.09 -> 24.09`
  - `24.09 -> 25.09`
  - `25.09 -> 26.03`

### GWAS Sources

Use GWAS data in increasing complexity:

#### Stage 1: Open Targets Genetics-derived evidence

Use Open Targets genetics/GWAS evidence where available:

- GWAS association support
- Locus-to-Gene / L2G-style scores
- credible set support
- datasource-specific genetics score
- number of genetics evidence records for a disease-gene pair

This avoids downloading full GWAS summary statistics at the start.

#### Stage 2: GWAS Catalog curated associations

Use the NHGRI-EBI GWAS Catalog curated associations table:

- trait/disease ontology mapping
- reported genes where available
- mapped genes near associated variants
- p-value, odds ratio/effect size if available
- study accession and PMID metadata

This is still lightweight compared with full summary statistics.

#### Stage 3: Selected full summary statistics for case studies

Only for a small set of diseases:

- Alzheimer disease
- Parkinson disease
- inflammatory bowel disease
- type 2 diabetes
- coronary artery disease

Use these for a focused case study, not as the core benchmark dependency.

### Disease Features

Sources:

- Open Targets disease metadata
- HPO disease phenotype annotations
- HPO ontology

Feature groups:

- phenotype term bag / TF-IDF / ontology propagation
- phenotype semantic similarity to diseases with known genes
- disease degree in training snapshot
- disease ontology ancestors
- optional disease text features from metadata

### Gene Features

Sources:

- Open Targets target metadata
- GOA human annotations
- GO ontology
- Reactome pathway mapping
- STRING human physical PPI
- HPO gene phenotype annotations
- MGI mouse gene phenotype and disease reports

Feature groups:

- GO term bag / ontology-propagated GO features
- Reactome pathway bag
- STRING degree and local network features
- HPO gene phenotype features
- mouse phenotype bridge features
- gene popularity / degree features, used both as features and bias controls

## Model Design

### Overview

`GenoTIP-DGP` is a lightweight pairwise ranker.

Input:

- disease `d`
- candidate gene `g`
- timestamp/snapshot `t`

Output:

- score `s(d, g, t)` where larger means more likely future disease-gene association

Main components:

1. Genetics prior module
2. Phenotype-gene bridge module
3. Biomedical network/function module
4. Temporal-safe feature assembler
5. PU-calibrated ranker

### 1. Genetics Prior Module

Goal:

Estimate whether GWAS evidence supports gene `g` for disease/trait `d`.

Recommended genetics-prior sources:

1. Open Targets L2G / genetics evidence, when available.
2. MAGMA gene-level association scores from GWAS summary statistics.
3. PoPS gene prioritization scores derived from MAGMA/polygenic signal and gene features.

Candidate features:

- `gwas_l2g_score_max`
- `gwas_l2g_score_mean`
- `gwas_evidence_count`
- `gwas_credible_set_count`
- `gwas_min_pvalue`
- `gwas_trait_match_score`
- `gwas_reported_gene_flag`
- `gwas_mapped_gene_flag`
- `gwas_colocalization_support` if available
- `magma_gene_z`
- `magma_gene_pvalue_neglog10`
- `magma_gene_rank_percentile`
- `pops_score`
- `pops_rank_percentile`
- `pops_locus_top_gene_flag`

Important rule:

Features for a temporal training snapshot must be timestamp-safe. A `25.09 -> 26.03` experiment must not use GWAS evidence that only appeared after `25.09` unless the experiment is explicitly marked as non-temporal or "latest-evidence" diagnostic.

### MAGMA and PoPS Integration

MAGMA and PoPS should be used as features, not labels.

MAGMA:

- Input: GWAS summary statistics for a disease/trait, reference LD panel, gene annotation.
- Output: gene-level association statistics.
- Use in `GenoTIP-DGP`: disease-gene pair features such as gene-level Z-score, `-log10(p)`, and within-trait rank percentile.

PoPS:

- Input: MAGMA-like gene-level signal plus large gene feature matrices.
- Output: gene prioritization score for each gene under a trait.
- Use in `GenoTIP-DGP`: disease-gene pair features such as PoPS score, PoPS percentile, and whether the gene is top-ranked in a GWAS locus.

Do not train the main DGP model only on raw MAGMA/PoPS scores. They should be combined with phenotype, function, network, temporal, and PU features.

Recommended feature aggregation when one disease maps to multiple GWAS studies:

```text
magma_max_neglog10p
magma_mean_neglog10p
magma_best_rank_percentile
magma_study_count
pops_max_score
pops_mean_score
pops_best_rank_percentile
pops_study_count
trait_mapping_confidence
```

Recommended first-stage implementation:

1. Use Open Targets genetics/L2G-derived features first because they are already disease-gene oriented.
2. Add MAGMA scores for a small disease subset with high-quality public summary statistics.
3. Add PoPS for the same subset.
4. Compare:
   - no genetics
   - Open Targets L2G only
   - MAGMA only
   - PoPS only
   - L2G + MAGMA + PoPS

Leakage warning:

If Open Targets target-disease labels include GWAS-derived evidence, and the model also uses GWAS-derived features, the evaluation can become circular. The primary temporal benchmark should therefore include a leakage-control setting:

- exclude target-disease pairs whose only support is genetics/GWAS evidence, or
- build labels from non-genetics evidence sources, or
- report a separate "genetics-label-inclusive" diagnostic result.

The strongest claim should come from a setting where GWAS features predict future or non-genetics-supported disease-gene associations, not merely recover labels generated from the same GWAS evidence.

### 2. Phenotype-Gene Bridge Module

Goal:

Support cold diseases and diseases with sparse GWAS evidence.

For a disease `d`, collect phenotype terms from HPO. For a gene `g`, collect gene-associated phenotype terms from HPO/MGI.

Candidate features:

- disease-gene HPO Jaccard similarity
- Resnik/BMA semantic similarity if ontology tooling is available
- number of shared phenotype ancestors
- shortest path / ancestor overlap in HPO
- mouse phenotype bridge count

This module is essential because GWAS is rich for common diseases but weak for rare diseases.

### 3. Biomedical Network/Function Module

Goal:

Capture biological plausibility without relying only on known GDA propagation.

Candidate features:

- GO overlap between candidate gene and known training genes for disease `d`
- Reactome pathway overlap
- STRING proximity to known training disease genes
- STRING degree
- random-walk score from disease training genes to candidate gene
- KGE/node2vec embedding similarity, optional

For cold disease split, features that require known disease genes must be disabled or replaced by phenotype/GWAS features.

### 4. Temporal-Safe Feature Assembler

Construct a pairwise feature vector:

```text
x(d, g, t) = [
  genetics_prior(d, g, t),
  phenotype_bridge(d, g, t),
  network_function(d, g, t),
  disease_features(d, t),
  gene_features(g, t),
  bias_control_features(d, g, t)
]
```

Bias control features:

- gene training degree
- disease training degree
- Open Targets previous-release score
- number of known annotations

These features are useful for prediction, but must also be used in ablation and matched evaluation to show the method is not just exploiting popularity.

### 5. PU-Calibrated Ranker

Problem:

Unknown disease-gene pairs are not reliable negatives.

Training labels:

- Positive: known training associations from `25.09`
- Unlabeled: all other disease-gene pairs

Recommended training strategy:

1. Build unlabeled candidate pool.
2. Sample unlabeled pairs with degree-controlled matching.
3. Train a base ranker:
   - LightGBM LambdaRank
   - XGBoost ranker
   - pairwise logistic ranker
4. Estimate reliable negatives or low-risk unlabeled pairs using PU logic:
   - low genetics prior
   - low phenotype bridge
   - low network proximity
   - matched gene/disease degree
5. Re-train with PU-calibrated weights:
   - positives weight = 1
   - reliable unlabeled negatives weight = lower confidence
   - ambiguous unlabeled pairs downweighted

This gives a model contribution without requiring a heavy GNN.

## Training Pipeline

### Step 1: Normalize Snapshots

Build:

- `data/processed/open_targets/25.09/gda_edges.tsv`
- `data/processed/open_targets/26.03/gda_edges.tsv`
- disease mapping table
- gene mapping table

Required columns:

```text
disease_id	gene_id	score	source_release
```

### Step 2: Build Temporal Split

For `25.09 -> 26.03`:

- `train_pos = edges_25_09`
- `test_pos = edges_26_03 - edges_25_09`
- `valid_pos`: either a held-out subset of `25.09` or a prior release if available
- `unlabeled`: disease-gene pairs not in train positives

### Step 3: Build Candidate Sets

Candidate modes:

1. Genome-wide ranking:
   - all valid protein-coding target genes

2. Matched candidate ranking:
   - test positives plus degree-matched unlabeled genes

3. Low-degree disease ranking:
   - diseases with few known genes in `25.09`

### Step 4: Train Models

Initial models:

- gene popularity baseline
- previous-release score baseline
- LightGBM without GWAS
- LightGBM with GWAS
- LightGBM with GWAS + PU calibration

Only after this:

- KGE baseline
- MiGCN / INDIGENA / FusionGDA adapters

## Evaluation

Primary:

- HR@10
- MAP@10
- MRR
- AUPRC

Secondary:

- AUROC
- runtime
- memory
- GPU hours

Required slices:

- all diseases
- cold/low-degree diseases
- GWAS-rich diseases
- GWAS-sparse diseases
- high-degree genes vs low-degree genes
- popularity-controlled candidate set

## Ablations

Essential ablations:

1. No GWAS features
2. GWAS features only
3. No phenotype bridge
4. No network/function features
5. No PU calibration
6. Random negative sampling instead of degree-controlled unlabeled sampling
7. Random split vs temporal split

The most important claim is not only that `GenoTIP-DGP` performs better, but why:

- GWAS helps future discovery
- phenotype bridge helps GWAS-sparse/cold disease cases
- PU calibration prevents false certainty from unknown negatives

## Expected Findings

Hypotheses:

1. Random splits overestimate performance for most methods.
2. Popularity baselines are surprisingly strong.
3. GWAS-derived features improve temporal prediction for common/GWAS-rich diseases.
4. Phenotype bridge features improve cold or GWAS-sparse diseases.
5. PU calibration improves AUPRC/MAP under matched unlabeled candidate sets.
6. A lightweight genetics-informed ranker can match or outperform heavier graph models under realistic temporal evaluation.

## Risks and Mitigations

### Risk 1: GWAS data overlaps with Open Targets labels

Mitigation:

- separate "genetics-evidence label leakage" checks
- report a version excluding pairs where the target label is directly generated from the same genetics evidence
- use genetics features as an ablation, not the only model signal

### Risk 2: GWAS coverage is biased toward common diseases

Mitigation:

- report GWAS-rich and GWAS-sparse disease slices
- use phenotype bridge for rare/cold diseases
- avoid claiming universal gains across all disease classes

### Risk 3: Disease/trait mapping is noisy

Mitigation:

- use EFO/MONDO/HPO mappings where available
- keep unmapped traits out of the primary benchmark
- report mapping coverage

### Risk 4: Temporal evidence leakage

Mitigation:

- first benchmark v0 can use release-level snapshots
- later benchmark should timestamp GWAS evidence more strictly
- all "latest-evidence" runs must be clearly marked as diagnostic, not primary temporal results

## Minimal Implementation Plan

1. Finish Open Targets `26.03` small-batch download.
2. Convert `25.09` and `26.03` association parquet files to normalized TSV.
3. Build `25.09 -> 26.03` temporal split.
4. Implement popularity and previous-release-score baselines.
5. Add GWAS-derived feature table from Open Targets genetics/evidence or GWAS Catalog curated associations.
6. Train LightGBM ranker without GWAS.
7. Train LightGBM ranker with GWAS.
8. Add PU calibration.
9. Run ablations and slice analysis.
10. Only then adapt external methods for the main comparison table.

## External References

- Open Targets Platform evidence documentation: https://platform-docs.opentargets.org/evidence
- Open Targets Genetics paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC7778936/
- GWAS Catalog: https://www.ebi.ac.uk/gwas/
- GWAS Catalog summary statistics documentation: https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics
