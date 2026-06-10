# Benchmark Spec: Robust Disease-Gene Prediction

Date: 2026-06-08

## Scope

This benchmark evaluates disease-gene prediction as a ranking problem under realistic discovery constraints. It is designed for AAAI-style claims where random-split AUROC alone is not sufficient.

## Tasks

### Task 1: Gene Ranking for Known Disease

Input: a disease with at least one known training association.

Output: ranked candidate genes.

Primary use: compare with classic DGP papers.

### Task 2: Cold Disease Gene Ranking

Input: a disease with no disease-gene training edges, but with phenotype/ontology/text/evidence features.

Output: ranked candidate genes.

Primary use: test inductive generalization.

### Task 3: Temporal Discovery Prediction

Input: associations and evidence available before cutoff year T.

Output: ranked candidate genes that are validated by associations appearing after T.

Primary use: test real discovery utility.

### Task 4: Positive-Unlabeled Ranking

Input: positives plus unlabeled disease-gene pairs.

Output: calibrated probability/ranking scores without assuming unlabeled pairs are true negatives.

Primary use: reduce false evaluation confidence from random negative sampling.

## Data Snapshot Policy

Every dataset must be versioned with:
- source name
- download URL
- download date
- upstream version or release date
- checksum
- license/access notes

Recommended sources:
- Open Targets Platform associations and evidence downloads.
- HPO `phenotype.hpoa` and gene annotation files.
- MGI `MGI_GenePheno.rpt` and `MGI_Geno_DiseaseDO.rpt`.
- GO and Reactome annotations.
- STRING or BioGRID PPI.
- TDC GDA / DisGeNET compatibility task where license permits.
- Older public DisGeNET snapshots only when access/licensing is clear.

## Entity Normalization

Genes:
- primary ID: Ensembl Gene ID when available
- secondary: HGNC symbol, Entrez ID
- keep mapping table and unresolved IDs

Diseases:
- primary ID: EFO or MONDO where available
- secondary: DOID, OMIM, Orphanet, UMLS CUI
- keep exact source identifier and cross-reference mapping

Phenotypes:
- primary ID: HPO term
- preserve evidence codes/frequency where available

## Splits

### Split A: Random Edge

Purpose: comparability only.

Rules:
- split known positive GDA edges into train/valid/test
- sample candidate unlabeled pairs for ranking
- report as non-primary result

### Split B: Cold Disease

Purpose: disease-level induction.

Rules:
- all disease-gene edges for test diseases are removed from training
- test diseases may retain non-GDA features such as phenotypes, descriptions, ontology links, or Open Targets non-label evidence only if timestamp-safe
- report by disease degree bucket

### Split C: Cold Gene

Purpose: gene-level induction.

Rules:
- all disease-gene edges for test genes are removed from training
- gene features may include sequence, GO/pathway, PPI, constraint, or expression features if timestamp-safe
- report by gene degree bucket

### Split D: Temporal

Purpose: future discovery prediction.

Rules:
- choose one or more cutoffs, e.g. 2021, 2022, 2023
- train on associations/evidence available at or before cutoff
- test on associations first appearing after cutoff
- remove evidence leakage from sources that postdate the cutoff

### Split E: Degree-Stratified

Purpose: evaluate hard low-information cases.

Buckets:
- disease degree: 1, 2-5, 6-20, >20 known genes
- gene degree: 1, 2-5, 6-20, >20 known diseases

### Split F: Popularity-Controlled

Purpose: avoid models succeeding by ranking popular genes.

Rules:
- for each positive, sample unlabeled candidates matched by gene degree and feature availability
- optionally match by publication/evidence count when available
- report alongside full-candidate ranking

## Candidate Sets

Use two candidate modes:

1. Genome-wide candidate ranking: all valid genes after filtering.
2. Matched candidate ranking: positives plus matched unlabeled candidates.

Genome-wide ranking is the primary biomedical use case. Matched ranking is a diagnostic stress test.

## Metrics

Primary:
- HR@1, HR@3, HR@10, HR@50
- MAP@1, MAP@10, MAP@50
- MRR
- AUPRC over candidate set

Secondary:
- AUROC
- Precision@K
- Recall@K
- calibration curves / expected calibration error
- training time, peak memory, GPU hours

Report all metrics with bootstrap confidence intervals over diseases, not only over edges.

## Baselines

### Always Run

- Popularity baseline: rank by gene degree or known evidence count.
- Random walk: RWRH / PRINCE-style propagation.
- Katz or network proximity baseline.
- node2vec/metapath2vec embeddings + logistic regression or LightGBM.
- KGE: DistMult, ComplEx, RotatE, TuckER if feasible.
- PU learner: nnPU/uPU or PULCPBF-style implementation.

### Run When Code Works

- KDGene.
- MiGCN.
- FusionGDA.
- DGP-PGTN.
- INDIGENA.
- DGP-AMIO.
- Simple-HGN/HGT biomedical link prediction framework.

## Leakage Checks

Mandatory:
- no test GDA edge in training graph
- no duplicate association via mapped equivalent disease/gene IDs
- no post-cutoff evidence in temporal training
- no using DisGeNET-derived labels as both feature and test label
- no negative pair drawn from a later positive without marking temporal conflict

## Compute Budget

Target:
- first benchmark pass: CPU or single modest GPU
- each baseline should finish within hours, not days
- expensive models are optional comparators, not required for the main method

## Main Claim Template

Preferred claim:

> Our benchmark shows that many existing DGP methods lose substantial performance under temporal, cold-disease, and PU settings. A lightweight PU-calibrated ranker with timestamp-safe biomedical features achieves state-of-the-art ranking performance under these realistic settings while requiring modest compute.

Avoid:

> We achieve the highest AUROC on random negative split.

That claim is weak if random negatives and entity leakage are present.

