#!/usr/bin/env python3
"""Build leakage-safe temporal candidates for future disease-gene discovery."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


KEY_COLUMNS = ["disease_id", "gene_id"]


def sample_temporal_candidates(
    train_edges: pd.DataFrame,
    future_edges: pd.DataFrame,
    *,
    gene_universe: list[str],
    max_new_positives: int | None,
    unlabeled_per_positive: int,
    seed: int,
) -> pd.DataFrame:
    train = _dedupe_edges(train_edges)
    future = _dedupe_edges(future_edges)
    train_pairs = set(train[KEY_COLUMNS].itertuples(index=False, name=None))
    future_pairs = set(future[KEY_COLUMNS].itertuples(index=False, name=None))
    rng = np.random.default_rng(seed)

    new_edges = future[
        [
            pair not in train_pairs
            for pair in future[KEY_COLUMNS].itertuples(index=False, name=None)
        ]
    ][KEY_COLUMNS].reset_index(drop=True)
    if max_new_positives is not None and len(new_edges) > max_new_positives:
        new_edges = new_edges.sample(n=max_new_positives, random_state=seed).reset_index(drop=True)

    positives = new_edges.copy()
    positives["label"] = 1
    positives["candidate_type"] = "new_future"

    unlabeled_rows: list[dict[str, object]] = []
    genes = sorted(set(map(str, gene_universe)))
    for disease_id, group in positives.groupby("disease_id", sort=True):
        n_needed = len(group) * unlabeled_per_positive
        available = [
            gene_id
            for gene_id in genes
            if (str(disease_id), gene_id) not in train_pairs
            and (str(disease_id), gene_id) not in future_pairs
        ]
        if not available or n_needed <= 0:
            continue
        sampled = rng.choice(available, size=min(n_needed, len(available)), replace=False)
        unlabeled_rows.extend(
            {
                "disease_id": str(disease_id),
                "gene_id": str(gene_id),
                "label": 0,
                "candidate_type": "still_unseen",
            }
            for gene_id in sampled
        )

    unlabeled = pd.DataFrame(unlabeled_rows, columns=["disease_id", "gene_id", "label", "candidate_type"])
    out = pd.concat([positives, unlabeled], ignore_index=True)
    return out.drop_duplicates(KEY_COLUMNS).sample(frac=1.0, random_state=seed).reset_index(drop=True)


def _dedupe_edges(edges: pd.DataFrame) -> pd.DataFrame:
    missing = set(KEY_COLUMNS) - set(edges.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")
    return edges.drop_duplicates(KEY_COLUMNS).reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--train-edges", type=Path, required=True)
    parser.add_argument("--future-edges", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-new-positives", type=int, default=20000)
    parser.add_argument("--unlabeled-per-positive", type=int, default=5)
    parser.add_argument("--seed", type=int, default=13)
    args = parser.parse_args()

    train_edges = pd.read_csv(args.train_edges, sep="\t", usecols=KEY_COLUMNS)
    future_edges = pd.read_csv(args.future_edges, sep="\t", usecols=KEY_COLUMNS)
    gene_universe = sorted(set(train_edges["gene_id"].astype(str)) | set(future_edges["gene_id"].astype(str)))
    candidates = sample_temporal_candidates(
        train_edges,
        future_edges,
        gene_universe=gene_universe,
        max_new_positives=args.max_new_positives,
        unlabeled_per_positive=args.unlabeled_per_positive,
        seed=args.seed,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    candidates.to_csv(args.out, sep="\t", index=False)
    print(
        f"wrote {len(candidates)} candidates to {args.out} "
        f"({int(candidates['label'].sum())} new positives)"
    )


if __name__ == "__main__":
    main()
