# Disease Gene Prediction AAAI Roadmap

Date: 2026-06-08

## Goal

Build an AAAI-oriented disease gene prediction project with public data, modest compute, a strong benchmark, and a realistic path to SOTA under settings that matter biologically.

## Recommendation

Prioritize a benchmark-first paper around robust, inductive, positive-unlabeled disease-gene prediction. The most promising angle is not to chase a random-split AUROC number, but to expose and solve three weaknesses in current DGP evaluation:

1. Negative labels are usually sampled from unknown pairs, so many "negatives" are unlabeled positives.
2. Random edge splits leak disease and gene popularity; cold disease and future-discovery settings are much harder.
3. Heterogeneous KG expansion can add noise; more relations do not always help.

## Top Research Directions

### Direction A: Temporal Positive-Unlabeled Benchmark and Lightweight Ranker

Core idea: train on older public knowledge and evaluate on newly discovered GDAs. Treat unknown pairs as unlabeled, not true negatives. Use calibrated PU ranking, temporal negatives, and popularity-controlled evaluation.

Why it is promising:
- Strong practical relevance: predicts future discoveries rather than rediscovering held-out random edges.
- Low compute: LightGBM/XGBoost/logistic ranker plus node features, shallow KGE, or small GNN.
- AAAI-friendly contribution: benchmark + methodological fix + reproducibility.

Candidate method:
- Feature block: Open Targets evidence channels, HPO/DO phenotype similarity, GO/pathway summaries, STRING/PPI topology, gene constraint features if available.
- Learner: PU ranking or PULCPBF-style two-stage PU learning adapted to GDA ranking.
- Calibration: disease-degree and gene-degree controlled sampling; report performance by cold/warm disease and low/high degree genes.

### Direction B: Inductive Phenotype-to-Gene Prediction

Core idea: handle diseases represented only by HPO terms, without requiring the disease node to exist during training.

Why it is promising:
- INDIGENA shows this is a live 2026 direction and still leaves room for benchmark expansion.
- Public data are available from HPO, MGI, UPheno, OMIM-like public annotations, and PhEval-style cases.
- Compute can stay small using ontology embeddings, graph projection, and rankers.

Risk:
- Strong rare-disease ontology groups are already active; novelty must come from better benchmark design, PU calibration, or temporal validation.

### Direction C: Noise-Aware Biomedical KG Link Prediction

Core idea: adapt denoising/self-supervised or causal graph techniques to multi-source biomedical KGs, but keep the model lightweight.

Why it is promising:
- KDGene and MiGCN explicitly show noise and unseen-disease generalization are unresolved.
- A shallow KGE + denoising confidence model may beat heavier GNNs under fair splits.

Risk:
- Many papers already claim SOTA on conventional metrics. Need avoid random split only.

## Benchmark Design

### Data Sources

Use only public or reasonably accessible data:
- Open Targets Platform target-disease evidence.
- DisGeNET where licensing/access permits; otherwise use older open DisGeNET versions plus Open Targets/ClinGen/HPO alternatives.
- HPO phenotype annotations.
- MGI mouse genotype-disease/phenotype files for cross-species phenotype validation.
- STRING/BioGRID for PPI.
- GO/Reactome for gene function/pathway features.
- TDC GDA task as a compatibility baseline, but not as the main claim because random negatives can inflate performance.
- PhEval for phenotype-driven gene/variant prioritization evaluation style.

### Splits

Minimum benchmark suite:

1. Random edge split: included only for comparability.
2. Disease holdout: test diseases have no disease-gene training edges.
3. Gene holdout: test genes have no disease-gene training edges.
4. Temporal split: train on associations available before year T, test on newly added associations after T.
5. Degree-stratified split: separately report rare/low-degree diseases and singleton/low-degree genes.
6. Popularity-controlled split: match candidate genes by gene degree/publication/evidence availability where possible.

### Metrics

Primary:
- HR@1, HR@10, HR@50.
- MAP@K and MRR.
- AUPRC under fixed candidate sets.

Secondary:
- AUROC only as secondary, because it can look excellent under easy negatives.
- Calibration: expected calibration error or reliability curves for top-ranked candidates.
- Efficiency: CPU/GPU hours, memory, training time.

### Baseline Families

Classical:
- RWRH, PRINCE, DADA, GUILD, Katz, node2vec/metapath2vec + classifier.

Matrix/KGE:
- IMC, TransE, RotatE, DistMult, ComplEx, TuckER, CP-N3, KDGene.

Graph/self-supervised:
- VGAE/R-GCN, DGP-PGTN, MiGCN, Simple-HGN/HGT where code is available.

PU learning:
- nnPU/uPU, variational PU, PULCPBF, graph PU learning with heterophily handling.

Phenotype/ontology:
- semantic similarity baselines, ontology embedding methods, INDIGENA.

## Paper Seed List

High-priority DGP/subjournal:
- KDGene: knowledge graph completion for disease gene prediction using interactional tensor decomposition, Briefings in Bioinformatics, 2024.
- MiGCN: self-supervised mutual infomax GCN for disease-gene associations, Computers in Biology and Medicine, 2024.
- Heterogeneous biomedical entity representation learning for GDA prediction, Briefings in Bioinformatics, 2024.
- Predicting gene disease associations with KGE for diseases with curtailed information, NAR Genomics and Bioinformatics, 2024.
- MELGene: knowledge-enhanced multimodel ensemble learning for DGP, Briefings in Bioinformatics, 2026.
- INDIGENA: inductive prediction of disease-gene associations using phenotype ontologies, Bioinformatics, 2026.
- PhEval: standard benchmark for phenotype-driven variant and gene prioritisation, BMC Bioinformatics, 2025.

Top-conference transferable methods:
- SHINE, NeurIPS 2022: hypergraph/subhypergraph learning with pathway hyperedges.
- Variational PU learning, NeurIPS 2020: PU learning directly names disease gene identification as an application.
- PULCPBF, ICML 2024: controlled probability boundary fence for PU learning.
- Graph PU learning under heterophily, ICML 2024: relevant because biomedical graphs are heterogeneous and not always homophilic.
- Generic HGNN biomedical link-prediction benchmark, 2025: suggests strong generic HGNNs can match specialized biomedical models.
- AAAI 2024 multimodal KG fusion for DDI: transferable design for multi-source biomedical KG feature fusion.

## Near-Term Execution Plan

1. Create a paper registry with title, venue, year, task, data, split, code URL, metrics, and whether results are comparable.
2. Build a dataset downloader layer with versioned snapshots and checksums.
3. Implement random, cold-disease, cold-gene, temporal, and degree-stratified splits.
4. Reproduce CPU-light baselines first: RWR/Katz/node2vec/metapath2vec/KGE + LightGBM.
5. Add PU baselines and calibration.
6. Reproduce 3-5 recent DGP models with available code.
7. Propose our method only after benchmark exposes the dominant failure mode.

## SOTA Claim Strategy

The target claim should be:

"We achieve state-of-the-art performance under realistic temporal and inductive disease-gene prediction settings, while requiring only lightweight training resources."

Avoid claiming victory on random AUROC alone. If an existing method already reports AUROC above 0.98 on an easy split, treat that as a sign the split is saturated or leaky, not as the main battlefield.

