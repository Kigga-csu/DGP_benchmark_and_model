# Reproduction Plan

Date: 2026-06-08

## Principle

Start with methods that are public, lightweight, and diagnostic. Do not spend GPU time on large models until the benchmark splits are validated.

## Phase 0: Environment and Registry

Deliverables:
- `data/sources.tsv`
- `data/checksums.tsv`
- `results/runs.tsv`
- `results/leaderboard.tsv`

Actions:
1. Convert `docs/paper_registry.tsv` into a structured review table.
2. Verify each code URL is reachable.
3. Record license/access constraints before downloading data.

## Phase 1: Data Loader

Priority data:
1. HPO annotations.
2. Open Targets associations/evidence.
3. MGI mouse phenotype and disease files.
4. GO/Reactome gene annotations.
5. STRING/BioGRID PPI.
6. TDC GDA compatibility task.
7. DisGeNET only if access/licensing is clear.

Outputs:
- normalized gene table
- normalized disease table
- normalized phenotype table
- GDA edge table with source and timestamp
- feature tables

## Phase 2: Split Generator

Implement before model work:
- random edge split
- cold disease split
- cold gene split
- temporal split
- degree-stratified reporting buckets
- popularity-controlled candidate sampling

Unit checks:
- no test GDA in train graph
- no post-cutoff evidence in temporal train
- no duplicate disease/gene ID leakage
- stable split files from fixed seeds

## Phase 3: Lightweight Baselines

Run first:
1. popularity baseline
2. Katz / network proximity
3. random walk / RWR
4. node2vec or metapath2vec + logistic regression
5. KGE: DistMult / ComplEx / RotatE if quick
6. LightGBM or XGBoost ranker
7. PU baseline: nnPU/uPU or PULCPBF-style two-stage learner

Reason:
- these reveal whether the benchmark is too easy
- these are CPU-friendly
- these give strong ablations for an AAAI paper

## Phase 4: Recent Method Reproduction

Recommended order:

1. MiGCN
   - Code: https://github.com/biomed-AI/MiGCN
   - Reason: direct DGP, public code, reported AUROC not saturated.

2. KGE curtailed-information paper
   - Code/data: Zenodo links in paper.
   - Reason: lightweight KGE and disease generalization.

3. FusionGDA
   - Code: https://github.com/ZhaohanM/FusionGDA
   - Reason: strong multimodal 2024 baseline; may be heavier.

4. INDIGENA
   - Code: https://github.com/bio-ontology-research-group/indigena
   - Reason: current inductive phenotype-to-gene comparator.

5. DGP-PGTN
   - Code: https://github.com/catly/DGP-PGTN
   - Reason: interpretable graph-transformer baseline.

6. DGP-AMIO
   - Code: https://github.com/yangkaiyuan1027/DGP-AMIO
   - Data: https://zenodo.org/records/15081814
   - Reason: multi-source omics disease-specific baseline.

## Phase 5: Proposed Method

Only design after Phase 3 reveals failure modes.

Initial candidate:
- timestamp-safe feature extraction
- PU boundary-fence pseudo-labeling
- disease/gene degree calibration
- LightGBM LambdaRank or pairwise logistic ranker
- optional shallow graph embedding as feature, not end-to-end deep GNN

Expected compute:
- CPU feasible for main model
- optional one-GPU reproduction for heavier baselines

## First Milestone

A useful first milestone is:

> On one timestamped public snapshot, produce a leaderboard comparing popularity, RWR, KGE+ranker, and PU-ranker across random, cold-disease, and temporal splits.

This milestone can already support a workshop/preprint-style benchmark claim and guide whether the full AAAI submission is viable.

