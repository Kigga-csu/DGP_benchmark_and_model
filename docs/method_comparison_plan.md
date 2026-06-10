# Method Comparison Plan

Date: 2026-06-08

## Target Method

Working name: `GenoTIP-DGP`

Full name: Genetics-informed Temporal-Inductive Positive-Unlabeled Disease-Gene Prediction.

Main claim:

> Disease-gene prediction should be evaluated as temporal and positive-unlabeled ranking, not only random-split binary classification. A lightweight genetics-informed PU-calibrated ranker can integrate GWAS-derived evidence to improve realistic future-discovery and cold-disease settings without heavy GPU usage.

## Data Used by Our Method

Core labels:
- Open Targets target-disease direct associations from 25.09 and 26.03 for benchmark v0.
- Add 23.09 and 24.09 only after the first temporal benchmark is working.

Disease features:
- Open Targets disease metadata.
- HPO disease phenotype annotations.
- HPO ontology.

Gene features:
- Open Targets target metadata.
- GOA human annotations.
- GO ontology.
- Reactome pathway annotations.
- STRING human physical PPI.
- HPO gene phenotype annotations.
- MGI mouse gene phenotype and disease reports for phenotype bridge features.

Genetics features:
- Open Targets genetics/GWAS evidence where timestamp-safe.
- GWAS Catalog curated associations as a lightweight secondary source.
- Full GWAS summary statistics only for selected case studies, not benchmark v0.

Not used in v0:
- Full Open Targets evidence tables.
- DisGeNET full dump.
- PubMedBERT/ESM large embeddings.
- Whole biomedical KG dumps.

## Baseline Tiers

### Tier 0: Sanity and Leakage Baselines

Must run first:
- Random ranking.
- Gene popularity / target-degree ranking.
- Disease-degree prior.
- Open Targets association score from previous release as a naive temporal baseline.

Why:
- If our method cannot beat these under temporal splits, the setup or features are weak.
- Popularity baselines reveal whether performance is driven by well-studied genes.

### Tier 1: Lightweight Classical Baselines

Must run:
- Katz / common-neighbor style proximity on disease-gene graph.
- Random walk with restart / PRINCE-style propagation.
- node2vec or metapath2vec embedding + logistic regression.
- LightGBM/XGBoost ranker without PU calibration.

Why:
- CPU-friendly.
- Strong enough to make the benchmark credible.
- Easy to run across all splits.

### Tier 2: KGE Baselines

Must run if implementation is quick:
- DistMult.
- ComplEx.
- RotatE.
- TuckER if feasible.

Why:
- KDGene and many DGP methods are KG-completion style.
- KGE is much cheaper than large GNNs and directly comparable.

### Tier 3: PU Baselines

Must run:
- uPU / nnPU.
- PULCPBF-inspired boundary-fence PU learner.
- Degree-controlled negative sampling + ranker.

Why:
- This is the central methodological axis of our paper.
- Unknown disease-gene pairs should not be treated as true negatives.

### Tier 4: Recent DGP Methods

Run after benchmark v0:

| Method | Priority | Data Used in Paper | Why Compare | Risk |
|---|---:|---|---|---|
| KDGene | High | DisGeNET curated GDA, STRING, STITCH, GO, KEGG | Recent KG completion baseline; reports unseen-disease difficulty | Rebuilding exact KG may take time |
| MiGCN | High | OMIM GDA, gene-gene graph, disease-disease graph | Public code, direct DGP, self-supervised GCN | Dataset differs from Open Targets |
| FusionGDA | High | DisGeNET, TDC, protein sequences, disease descriptions | Strong multimodal recent baseline | Heavy PLM encoders; may exceed compute budget |
| INDIGENA | High for cold disease | HPO, MGI, UPheno, MGI disease reports | Direct inductive phenotype-to-gene comparator | 2026 method; may require ontology tooling |
| DGP-PGTN | Medium | disease-gene, gene-GO, gene-HPO, disease ontology/phenotype graph | Interpretable graph transformer baseline | Heavier and older |
| DGP-AMIO | Medium | PPI, omics, disease-specific datasets | Multi-source omics comparator | Less aligned with temporal GDA ranking |

## Primary Comparison Table for Paper

Report every method on:
- random split
- cold disease split
- temporal 23.09 -> 24.09
- temporal 24.09 -> 25.09
- temporal 25.09 -> 26.03
- low-degree disease bucket
- popularity-controlled candidate set

Primary metrics:
- HR@10
- MAP@10
- MRR
- AUPRC

Secondary metrics:
- AUROC
- runtime
- memory
- GPU hours

## Recommended First Leaderboard

Build the first leaderboard with:
1. Random.
2. Gene popularity.
3. Previous-release Open Targets score.
4. RWR/PRINCE-style propagation.
5. LightGBM ranker.
6. LightGBM + PU calibration.
7. KGE + ranker.

Only after this leaderboard is stable should we spend time reproducing MiGCN, FusionGDA, KDGene, and INDIGENA.
