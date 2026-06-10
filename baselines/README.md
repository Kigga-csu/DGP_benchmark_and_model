# Local Baselines

Implement local baselines before adapting external methods.

## Required Baselines

1. `random`
   - Assign random scores to candidate disease-gene pairs.

2. `gene_popularity`
   - Rank genes by training-set degree.

3. `previous_release_score`
   - Use the Open Targets score from the previous release as a temporal baseline.

4. `lightgbm_ranker`
   - Lightweight feature ranker using disease, gene, phenotype, pathway, and network features.

5. `pu_ranker`
   - Positive-unlabeled calibrated version of the ranker.

## Standard Output

All baselines should write:

```text
disease_id	gene_id	score	method_id	split
```

## First Implementation Order

Start with:

1. `gene_popularity`
2. `previous_release_score`
3. `random`

These three expose leakage and split difficulty before any complex model is introduced.

