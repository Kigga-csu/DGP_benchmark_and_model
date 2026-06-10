# Method Wrapper Interface

Every reproduced method should expose one wrapper script under `wrappers/`.

## Required Command Shape

```bash
python wrappers/<method_id>.py \
  --train data/processed/splits/<split_name>/train.tsv \
  --valid data/processed/splits/<split_name>/valid.tsv \
  --test data/processed/splits/<split_name>/test.tsv \
  --features data/processed/features \
  --out results/predictions/<method_id>/<split_name>.tsv
```

## Required Prediction Output

Each wrapper must write a TSV with:

```text
disease_id	gene_id	score	method_id	split
```

Scores must be higher for more likely disease-gene associations.

## Reproduction Policy

- Do not modify external method code directly unless necessary.
- Put adaptation code in `wrappers/`.
- Record any required patches or environment changes in `docs/method_reproduction_playbook.md`.
- If a method cannot run on Open Targets splits, keep it as a native-dataset comparison and mark it as not directly comparable.

## Priority

Implement wrappers in this order:

1. Lightweight internal baselines.
2. MiGCN.
3. INDIGENA.
4. FusionGDA.
5. KDGene.
6. DGP-PGTN / DGP-AMIO / Biomedical HGNN LP.

