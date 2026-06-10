# Method Reproduction Playbook

Date: 2026-06-08

## Direction

Target method: `TIPU-DGP`, a temporal-inductive positive-unlabeled disease-gene ranker.

Benchmark v0 should compare `25.09 -> 26.03` Open Targets direct associations. Larger historical releases can be added after the first leaderboard works.

## Code Download

Method repositories are listed in:

- `external/method_repos.tsv`

Dry run:

```bash
python scripts/download_methods.py --methods external/method_repos.tsv --dry-run
```

Clone/update:

```bash
python scripts/download_methods.py --methods external/method_repos.tsv
```

If network access is blocked in Codex, run the same command manually in a terminal with network access.

## Comparison Tiers

### Tier 0: Sanity Baselines

Implement locally before external repos:

- random ranking
- gene popularity ranking
- previous-release Open Targets score

These should be extremely fast and establish whether the temporal split is meaningful.

### Tier 1: Lightweight ML Baselines

Implement locally:

- RWR/PRINCE-style graph propagation
- Katz or network proximity
- node2vec/metapath2vec + logistic regression or LightGBM
- LightGBM/XGBoost ranker

### Tier 2: PU Baselines

Implement locally:

- uPU/nnPU
- PULCPBF-style boundary-fence pseudo-negative selection
- degree-controlled negative sampling + ranker

### Tier 3: External DGP Methods

Clone and adapt:

- MiGCN
- INDIGENA
- FusionGDA
- KDGene
- DGP-PGTN
- DGP-AMIO

## Direct Comparability

Directly comparable methods are those that can consume our train/valid/test disease-gene edge splits and output disease-gene scores.

Not directly comparable:

- Methods requiring their original DisGeNET/OMIM-specific dataset with no easy remapping.
- Methods whose code only supports a fixed disease panel.
- Methods requiring large precomputed embeddings we cannot reproduce.

These can still appear in a separate "native-dataset reproduction" table, but not in the main Open Targets benchmark table.

## First Reproduction Milestone

1. Finish Open Targets `26.03` small-batch download.
2. Convert `25.09` and `26.03` parquet associations into normalized TSV edge tables.
3. Build the temporal split:
   - train: associations present in `25.09`
   - test positives: associations newly present in `26.03`
4. Run Tier 0 baselines.
5. Run local LightGBM + PU baselines.
6. Only then adapt external methods.

## External Reproduction Status

### MiGCN native OMIM smoke run

Status: complete on CPU.

Local path:

- `external/methods/MiGCN`

Compatibility fixes applied:

- allow import without CUDA in `gpu_manager.py`
- skip `torch.cuda.set_device` when CUDA is unavailable in `main.py`
- convert `dict_keys` to `list` before `random.sample` in `load_data.py`
- avoid multiprocessing globals in `metrics.py` for Python 3.12/macOS compatibility
- replace removed NumPy 2.0 `np.asfarray` calls with `np.asarray(..., dtype=float)`

Command:

```bash
python main.py \
  -dataset ./OMIM/bigraph/cross1 \
  -emb_dim 64 \
  -hid_dim 64 \
  -layer_size '[64]' \
  -batch_size 256 \
  -mi_batch_size 1000 \
  -neg_num 2 \
  -num_epochs 5 \
  -learning_rate 0.005 \
  -dropout 0.3 \
  -reg 0.001 \
  -gamma 0.1 \
  -k 0.5 \
  -mi_kind js \
  -alpha 3 \
  -beta 0.1 \
  -seed 2022 \
  -type 3 \
  -gpu_id -1 \
  -Ks '[1,5,10]'
```

Best/last epoch at 5 epochs:

| Metric | Value |
|---|---:|
| AUC | 0.76288 |
| Precision@1 | 0.02904 |
| Precision@5 | 0.01674 |
| Precision@10 | 0.01204 |
| Recall@1 | 0.02662 |
| Recall@5 | 0.07750 |
| Recall@10 | 0.11095 |

Important limitation:

- This is a native MiGCN OMIM split, not the Open Targets `25.09 -> 26.03` temporal benchmark.
- It should be reported in a "native reproduction" table, not the main Open Targets leaderboard.
- Direct benchmark adaptation requires generating MiGCN-format `train.txt`, `test.txt`, `item_graph.txt`, and `user_graph.txt` from our Open Targets split.

### MiGCN adapted to Open Targets temporal sample

Status: complete.

Dataset:

- Train positives: 20,000 sampled `25.09` Open Targets direct associations.
- Score pairs: 100,000 sampled `26.03` future direct associations, matching the TIPU-DGP sample evaluation setup.
- Diseases: 12,373.
- Genes: 18,221.
- User/item graphs: train-only bipartite projection graphs. No `26.03` future labels are used to build graphs.

Preparation command:

```bash
python scripts/prepare_migcn_benchmark.py \
  --train-edges data/processed/open_targets/25.09/gda_edges.tsv \
  --future-edges data/processed/open_targets/26.03/gda_edges.tsv \
  --out-dir data/processed/migcn/open_targets_25_09_to_26_03_sample \
  --max-train-positives 20000 \
  --max-score-pairs 100000 \
  --max-neighbors 20 \
  --seed 13
```

MiGCN command:

```bash
python main.py \
  -dataset /Users/wangshixian/Documents/project/disease_gene_predict/data/processed/migcn/open_targets_25_09_to_26_03_sample \
  -emb_dim 32 \
  -hid_dim 32 \
  -layer_size '[32]' \
  -batch_size 512 \
  -mi_batch_size 2000 \
  -neg_num 2 \
  -num_epochs 3 \
  -learning_rate 0.005 \
  -dropout 0.3 \
  -reg 0.001 \
  -gamma 0.1 \
  -k 0.5 \
  -mi_kind js \
  -alpha 3 \
  -beta 0.1 \
  -seed 2022 \
  -type 3 \
  -gpu_id -1 \
  -Ks '[1,5,10]' \
  -skip_eval 1 \
  -score_pairs /Users/wangshixian/Documents/project/disease_gene_predict/data/processed/migcn/open_targets_25_09_to_26_03_sample/score_pairs.tsv \
  -score_out /Users/wangshixian/Documents/project/disease_gene_predict/results/predictions/migcn/open_targets_25_09_to_26_03_sample.tsv
```

Unified evaluator command:

```bash
python scripts/evaluate_tipu_dgp.py \
  --predictions results/predictions/migcn/open_targets_25_09_to_26_03_sample.tsv \
  --train-edges data/processed/open_targets/25.09/gda_edges.tsv \
  --future-edges data/processed/open_targets/26.03/gda_edges.tsv \
  --out results/predictions/migcn/eval_open_targets_25_09_to_26_03_sample.tsv \
  --k 10 100 1000
```

Result on the shared temporal sample:

| Method | AUROC | AUPRC | P@10 | P@100 | P@1000 |
|---|---:|---:|---:|---:|---:|
| MiGCN adapted, 3 epochs | 0.509405 | 0.172407 | 0.000 | 0.010 | 0.120 |
| TIPU-DGP HPO/u5 | 0.386592 | 0.137595 | 0.000 | 0.090 | 0.077 |

Interpretation:

- MiGCN adapted is currently stronger on AUROC, AUPRC, and P@1000.
- TIPU-DGP is currently stronger on P@100.
- The next TIPU-DGP target is to exceed MiGCN adapted's AUROC 0.509405, AUPRC 0.172407, and P@1000 0.120 while preserving P@100 near or above 0.090.
